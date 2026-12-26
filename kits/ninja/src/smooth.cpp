// SPDX-License-Identifier: GPL-3.0-or-later
// Loop subdivision is linear: each new point is a weighted sum of the points before it, by weights the surface's
// connections alone give. So the weights of the original corners are worked out once, and each new point becomes the
// same sum of the corners' parts, which each joint then moves as it moves the corners: rounding and posing come to the
// same in either order. The rest pose only says which corners meet, and what the normals are.
#include "smooth.hpp"

#include <sonar/base/hash.hpp>
#include <sonar/base/hash_map.hpp>

#include <algorithm>
#include <cmath>
#include <cstring>

namespace sonar::ninja {
namespace {

constexpr float weld_distance = 0.005f;       // corners nearer than this in the rest pose are one
constexpr double cell = 0.01;                 // the weld's grid, whose neighbours a corner searches
constexpr float whole_tolerance = 0.05f;      // how far a vertex's weights may sum from 1 and be taken as 1
constexpr uint64_t triangle_limit = 1u << 22; // of the rounded model

// Rows of weights: row i is entries[starts[i]] up to entries[starts[i + 1]].
struct Entry {
    uint32_t column;
    double weight;
};
struct Matrix {
    Vector<uint32_t> starts;
    Vector<Entry> entries;
    uint32_t rows() const { return static_cast<uint32_t>(starts.size()) - 1u; }
    bool begin() { return starts.push_back(0u); }
    bool end_row() { return starts.push_back(static_cast<uint32_t>(entries.size())); }
};

// One row being summed, its columns kept in the order they came.
class Sum {
  public:
    bool reset(uint32_t columns) { return weights_.resize(columns, 0.0) && seen_.resize(columns, uint8_t{0}); }
    bool add(uint32_t column, double weight) {
        if (!seen_[column]) {
            seen_[column] = 1;
            if (!touched_.push_back(column))
                return false;
        }
        weights_[column] += weight;
        return true;
    }
    bool add_row(const Matrix& m, uint32_t row, double weight) {
        for (uint32_t i = m.starts[row]; i < m.starts[row + 1]; ++i)
            if (!add(m.entries[i].column, weight * m.entries[i].weight))
                return false;
        return true;
    }
    bool take(Matrix& out) {
        for (uint32_t c : touched_) {
            if (weights_[c] != 0.0 && !out.entries.push_back(Entry{c, weights_[c]}))
                return false;
            weights_[c] = 0.0;
            seen_[c] = 0;
        }
        touched_.clear();
        return out.end_row();
    }

  private:
    Vector<double> weights_;
    Vector<uint8_t> seen_;
    Vector<uint32_t> touched_;
};

// a times b, its first rows of a's.
bool multiply(const Matrix& a, uint32_t rows, const Matrix& b, uint32_t columns, Matrix& out) {
    Sum sum;
    if (!sum.reset(columns) || !out.begin())
        return false;
    for (uint32_t r = 0; r < rows; ++r) {
        for (uint32_t i = a.starts[r]; i < a.starts[r + 1]; ++i)
            if (!sum.add_row(b, a.entries[i].column, a.entries[i].weight))
                return false;
        if (!sum.take(out))
            return false;
    }
    return true;
}

struct Face {
    uint32_t points[3];
    uint32_t section;
    float uv[3][2];
    float colour[3][4];
};

struct Edge {
    uint32_t a, b;
    uint32_t opposite[2];
    uint32_t faces = 0;
    bool sharp = false;
    bool border() const { return faces != 2; }
};

// What stays sharp: points that keep their place, those after the vector's end not among them, and edges, by
// edge_key, that take a border's rule.
struct Sharp {
    Vector<uint8_t> points;
    HashMap<uint64_t, uint8_t> edges;
};

uint64_t edge_key(uint32_t a, uint32_t b) { return uint64_t{std::min(a, b)} << 32 | std::max(a, b); }

// One Loop step: faces' new faces, and step's rows the new points, the old ones first and then the edges' middles. An
// edge without exactly two faces is a border, whose points follow the border alone.
bool subdivide(const Vector<Face>& faces, uint32_t points, const Sharp& sharp, Vector<Face>& out, Sharp& still,
               Matrix& step) {
    HashMap<uint64_t, uint32_t> at;
    Vector<Edge> edges;
    for (const Face& f : faces)
        for (int k = 0; k < 3; ++k) {
            const uint32_t a = f.points[k], b = f.points[(k + 1) % 3], c = f.points[(k + 2) % 3];
            const auto found = at.try_emplace(edge_key(a, b), static_cast<uint32_t>(edges.size()));
            if (!found.value ||
                (found.inserted &&
                 !edges.push_back(Edge{std::min(a, b), std::max(a, b), {}, 0, sharp.edges.contains(edge_key(a, b))})))
                return false;
            Edge& e = edges[*found.value];
            if (e.faces < 2)
                e.opposite[e.faces] = c;
            ++e.faces;
        }

    // Each point's neighbours, its edges' other ends, and of them those along a border.
    struct Around {
        uint32_t count = 0, borders = 0; // borders: its sharp edges too
        bool open = false;
        uint32_t border[2] = {};
    };
    Vector<Around> around;
    Vector<uint32_t> starts, neighbours, filled;
    if (!around.resize(points) || !starts.resize(points + 1u, 0u) || !neighbours.resize(edges.size() * 2) ||
        !filled.resize(points, 0u))
        return false;
    for (const Edge& e : edges)
        for (int k = 0; k < 2; ++k) {
            Around& p = around[k ? e.b : e.a];
            ++p.count;
            p.open = p.open || e.border();
            if (e.border() || e.sharp) {
                if (p.borders < 2)
                    p.border[p.borders] = k ? e.a : e.b;
                ++p.borders;
            }
        }
    for (uint32_t i = 0; i < points; ++i)
        starts[i + 1] = starts[i] + around[i].count;
    for (const Edge& e : edges) {
        neighbours[starts[e.a] + filled[e.a]++] = e.b;
        neighbours[starts[e.b] + filled[e.b]++] = e.a;
    }

    const auto put = [&](uint32_t column, double weight) { return step.entries.push_back(Entry{column, weight}); };
    if (!step.begin())
        return false;
    for (uint32_t i = 0; i < points; ++i) {
        const Around& p = around[i];
        bool ok = true;
        const bool kept = i < sharp.points.size() && sharp.points[i];
        const bool ends = p.borders == 1 && !p.open; // one sharp edge runs out in a round surface, which it stays in
        if (p.count == 0 || kept || (p.borders != 0 && p.borders != 2 && !ends)) {
            ok = put(i, 1.0); // a point of no face, a sharp one, or where borders cross or end
        } else if (p.borders == 2) {
            ok = put(i, 0.75) && put(p.border[0], 0.125) && put(p.border[1], 0.125);
        } else {
            const double n = p.count, c = 0.375 + std::cos(2.0 * 3.14159265358979323846 / n) / 4.0;
            const double share = (0.625 - c * c) / n;
            ok = put(i, 1.0 - n * share);
            for (uint32_t k = starts[i]; ok && k < starts[i + 1]; ++k)
                ok = put(neighbours[k], share);
        }
        if (!ok || !step.end_row())
            return false;
    }
    for (const Edge& e : edges) {
        const bool inner = !e.border() && !e.sharp;
        const double end = inner ? 0.375 : 0.5;
        if (!put(e.a, end) || !put(e.b, end) || (inner && (!put(e.opposite[0], 0.125) || !put(e.opposite[1], 0.125))) ||
            !step.end_row())
            return false;
    }
    if (!still.points.assign(sharp.points.data(), sharp.points.size()))
        return false;
    for (uint32_t i = 0; i < edges.size(); ++i)
        for (uint32_t end : {edges[i].a, edges[i].b})
            if (edges[i].sharp && !still.edges.insert(edge_key(end, points + i), uint8_t{1}).value)
                return false;

    if (!out.reserve(faces.size() * 4))
        return false;
    for (const Face& f : faces) {
        // The three corners, then the middles of the edges from corner 0, 1 and 2.
        uint32_t p[6];
        float uv[6][2], colour[6][4];
        for (int k = 0; k < 3; ++k) {
            const int n = (k + 1) % 3;
            p[k] = f.points[k];
            p[3 + k] = points + *at.find(edge_key(f.points[k], f.points[n]));
            for (int c = 0; c < 2; ++c) {
                uv[k][c] = f.uv[k][c];
                uv[3 + k][c] = (f.uv[k][c] + f.uv[n][c]) * 0.5f;
            }
            for (int c = 0; c < 4; ++c) {
                colour[k][c] = f.colour[k][c];
                colour[3 + k][c] = (f.colour[k][c] + f.colour[n][c]) * 0.5f;
            }
        }
        static constexpr int split[4][3] = {{0, 3, 5}, {3, 1, 4}, {5, 4, 2}, {3, 4, 5}};
        for (const auto& corners : split) {
            Face made;
            made.section = f.section;
            for (int k = 0; k < 3; ++k) {
                made.points[k] = p[corners[k]];
                std::memcpy(made.uv[k], uv[corners[k]], sizeof made.uv[k]);
                std::memcpy(made.colour[k], colour[corners[k]], sizeof made.colour[k]);
            }
            if (!out.push_back(made))
                return false;
        }
    }
    return true;
}

// steps steps of faces: the last faces, and every point's weights of the first points.
bool loop(const Vector<Face>& faces, uint32_t points, const Sharp& sharp, uint32_t steps, Vector<Face>& out,
          Matrix& weights) {
    Vector<Face> now;
    Sharp held[2];
    if (!now.assign(faces.data(), faces.size()))
        return false;
    for (uint32_t s = 0; s < steps; ++s) {
        Vector<Face> next;
        Matrix step;
        held[(s + 1) % 2].points.clear();
        held[(s + 1) % 2].edges.clear();
        if (!subdivide(now, s == 0 ? points : weights.rows(), s == 0 ? sharp : held[s % 2], next, held[(s + 1) % 2],
                       step))
            return false;
        if (s == 0) {
            weights.starts.swap(step.starts);
            weights.entries.swap(step.entries);
        } else {
            Matrix product;
            if (!multiply(step, step.rows(), weights, points, product))
                return false;
            weights.starts.swap(product.starts);
            weights.entries.swap(product.entries);
        }
        now.swap(next);
    }
    out.swap(now);
    return true;
}

// The corners pushed out: passes times, by amount of what two steps would pull each corner in.
bool push_out(const Vector<Face>& faces, uint32_t points, const Sharp& sharp, uint32_t passes, double amount,
              Matrix& cage) {
    if (!cage.begin())
        return false;
    for (uint32_t i = 0; i < points; ++i)
        if (!cage.entries.push_back(Entry{i, 1.0}) || !cage.end_row())
            return false;
    if (passes == 0 || amount == 0.0)
        return true;
    Vector<Face> unused;
    Matrix pulled;
    Sum sum;
    if (!loop(faces, points, sharp, 2, unused, pulled) || !sum.reset(points))
        return false;
    for (uint32_t pass = 0; pass < passes; ++pass) {
        Matrix next;
        if (!next.begin())
            return false;
        for (uint32_t r = 0; r < points; ++r) {
            if (!sum.add_row(cage, r, 1.0) || !sum.add(r, amount))
                return false;
            for (uint32_t i = pulled.starts[r]; i < pulled.starts[r + 1]; ++i)
                if (!sum.add_row(cage, pulled.entries[i].column, -amount * pulled.entries[i].weight))
                    return false;
            if (!sum.take(next))
                return false;
        }
        cage.starts.swap(next.starts);
        cage.entries.swap(next.entries);
    }
    return true;
}

// ---- The rest pose ----

// Every node's matrix as the static walk makes it, whichever walk the model was compiled for: both start from it.
bool rest_pose(const sl_ninja_model& m, Vector<sl_mat34>& out) {
    const sl_mat34 identity = {{{1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 1, 0}}};
    if (!out.resize(m.nodes.size(), identity))
        return false;
    sl_mat34 saved = identity;
    for (size_t i = 0; i < m.nodes.size() && !(m.flags & SL_NINJA_COMPILE_MODEL); ++i) {
        const int32_t parent = m.nodes[i].parent;
        sl_ninja_node_transform(&m.nodes[i].node, parent >= 0 ? &out[static_cast<size_t>(parent)] : &identity, &saved,
                                &out[i]);
    }
    return true;
}

void rotate(const sl_mat34& a, const double* v, double* out) {
    for (int r = 0; r < 3; ++r)
        out[r] = a.m[r][0] * v[0] + a.m[r][1] * v[1] + a.m[r][2] * v[2];
}

double dot(const double* a, const double* b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

struct Point {
    double at[3] = {};
};

// Twice a triangle's area along its normal, by its corners' order.
void cross_of(const Point& a, const Point& b, const Point& c, double* out) {
    double u[3], v[3];
    for (int k = 0; k < 3; ++k) {
        u[k] = b.at[k] - a.at[k];
        v[k] = c.at[k] - a.at[k];
    }
    out[0] = u[1] * v[2] - u[2] * v[1];
    out[1] = u[2] * v[0] - u[0] * v[2];
    out[2] = u[0] * v[1] - u[1] * v[0];
}

// The root of a point's piece of surface.
uint32_t root_of(Vector<uint32_t>& up, uint32_t i) {
    while (up[i] != i)
        i = up[i] = up[up[i]];
    return i;
}

struct Cell {
    int64_t x, y, z;
    bool operator==(const Cell&) const = default;
};

struct OutKey {
    uint32_t point, colour, s, t;
    bool operator==(const OutKey&) const = default;
};

uint32_t float_word(float f) {
    uint32_t u;
    std::memcpy(&u, &f, sizeof u);
    return u;
}

// The parts of one new point: its corners' parts summed joint by joint.
struct JointSum {
    uint32_t joint;
    double weight, strength;
    double moment[3]; // the points times their weights
};

class Rounder {
  public:
    Rounder(sl_ninja_model& m, const sl_ninja_smooth& o) : m_(m), o_(o) {}

    Smoothed run() {
        if (!takes_all())
            return failed_ ? Smoothed::out_of_memory : Smoothed::left;
        if (failed_ || !weld() || !gather_faces())
            return failed_ ? Smoothed::out_of_memory : Smoothed::left;
        if (!shape() || !write())
            return Smoothed::out_of_memory;
        return Smoothed::done;
    }

  private:
    bool memory(bool ok) {
        failed_ = failed_ || !ok;
        return ok;
    }

    // Whether a section is rounded: not the CPU's, and not a hidden node's, whose surface may be left undrawn.
    bool rounds(const Section& s) const {
        return !(s.bits & strip_cpu) && !(m_.nodes[s.node].node.flags & SL_NINJA_EVAL_HIDE);
    }

    // Each vertex wholly its nodes': the view joint's part no more than what a console weight's rounding leaves.
    bool takes_all() {
        bool any = false;
        for (const Section& s : m_.sections) {
            if (!rounds(s))
                continue;
            for (uint32_t i = 0; i < s.vertex_count; ++i) {
                const Vertex& v = m_.vertices[s.first_vertex + i];
                float sum = 0.0f;
                for (uint32_t k = 0; k < v.part_count; ++k) {
                    const Part& part = m_.parts[v.first_part + k];
                    if (part.joint < m_.nodes.size())
                        sum += part.weight;
                    else if (part.normal[0] != 0.0f || part.normal[1] != 0.0f || part.normal[2] != 0.0f)
                        return false; // a colour write's normal, the eye's
                }
                if (!(std::fabs(sum - 1.0f) <= whole_tolerance))
                    return false;
            }
            any = any || s.index_count != 0;
        }
        return any && memory(rest_pose(m_, rest_));
    }

    // Its nodes' parts' weights scaled to sum to 1.
    double scale_of(const Vertex& v) const {
        double sum = 0.0;
        for (uint32_t k = 0; k < v.part_count; ++k)
            if (m_.parts[v.first_part + k].joint < m_.nodes.size())
                sum += m_.parts[v.first_part + k].weight;
        return 1.0 / sum;
    }

    // Corners that meet in the rest pose made one, which moves as the last of them.
    bool weld() {
        if (!memory(corner_of_.resize(m_.vertices.size(), none)))
            return false;
        HashMap<Cell, uint32_t> cells; // the first corner of each, the rest by next
        Vector<uint32_t> next;
        for (const Section& s : m_.sections) {
            if (!rounds(s))
                continue;
            for (uint32_t i = 0; i < s.vertex_count; ++i) {
                const uint32_t vertex = s.first_vertex + i;
                const Vertex& v = m_.vertices[vertex];
                Point p, n;
                const double scale = scale_of(v);
                for (uint32_t k = 0; k < v.part_count; ++k) {
                    const Part& part = m_.parts[v.first_part + k];
                    if (part.joint >= m_.nodes.size())
                        continue;
                    const sl_mat34& a = rest_[part.joint];
                    double at[3], turned[3];
                    const double q[3] = {part.position[0], part.position[1], part.position[2]};
                    const double w[3] = {part.normal[0], part.normal[1], part.normal[2]};
                    rotate(a, q, at);
                    rotate(a, w, turned);
                    for (int c = 0; c < 3; ++c) {
                        p.at[c] += scale * part.weight * (at[c] + a.m[c][3]);
                        n.at[c] += scale * part.weight * turned[c];
                    }
                }
                for (double c : p.at)
                    if (!(std::fabs(c) < 1e9))
                        return false; // not a surface this can take
                const Cell home{std::llround(p.at[0] / cell), std::llround(p.at[1] / cell),
                                std::llround(p.at[2] / cell)};
                uint32_t corner = none;
                double nearest = weld_distance;
                for (int64_t x = -1; x <= 1; ++x)
                    for (int64_t y = -1; y <= 1; ++y)
                        for (int64_t z = -1; z <= 1; ++z) {
                            const uint32_t* first = cells.find(Cell{home.x + x, home.y + y, home.z + z});
                            for (uint32_t c = first ? *first : none; c != none; c = next[c]) {
                                const double* q = corners_[c].at;
                                const double d = std::hypot(q[0] - p.at[0], q[1] - p.at[1], q[2] - p.at[2]);
                                if (d < nearest) {
                                    nearest = d;
                                    corner = c;
                                }
                            }
                        }
                if (corner == none) {
                    corner = static_cast<uint32_t>(corners_.size());
                    const auto slot = cells.try_emplace(home, none);
                    if (!memory(slot.value && next.push_back(*slot.value) && corners_.push_back(p) &&
                                facing_.push_back(Point{}) && source_.push_back(vertex)))
                        return false;
                    *slot.value = corner;
                }
                source_[corner] = vertex;
                corner_of_[vertex] = corner;
                const double length = std::sqrt(dot(n.at, n.at));
                for (int c = 0; c < 3 && length > 0.0; ++c)
                    facing_[corner].at[c] += n.at[c] / length;
            }
        }
        return true;
    }

    bool gather_faces() {
        for (uint32_t at = 0; at < m_.sections.size(); ++at) {
            const Section& s = m_.sections[at];
            for (uint32_t i = 0; rounds(s) && i + 2 < s.index_count; i += 3) {
                Face f;
                f.section = at;
                for (int k = 0; k < 3; ++k) {
                    const uint32_t vertex = s.first_vertex + m_.indices[s.first_index + i + static_cast<uint32_t>(k)];
                    const Vertex& v = m_.vertices[vertex];
                    f.points[k] = corner_of_[vertex];
                    std::memcpy(f.uv[k], v.uv, sizeof f.uv[k]);
                    for (int c = 0; c < 4; ++c)
                        f.colour[k][c] = v.colour[c];
                }
                if (f.points[0] == f.points[1] || f.points[1] == f.points[2] || f.points[0] == f.points[2])
                    continue;
                if (!memory(faces_.push_back(f)))
                    return false;
            }
        }
        return !faces_.empty() && (uint64_t{faces_.size()} << (2 * o_.steps)) <= triangle_limit;
    }

    // The corners with less surface around them than the sharp angle, but for those of an open edge, and
    // their faces.
    bool find_sharp() {
        if (o_.sharp_angle <= 0.0f)
            return true;
        const size_t corners = corners_.size();
        HashMap<uint64_t, uint32_t> uses;
        Vector<double> around;
        if (!around.resize(corners, 0.0) || !sharp_.points.resize(corners, uint8_t{1}))
            return false;
        for (const Face& f : faces_)
            for (int k = 0; k < 3; ++k) {
                const auto found = uses.try_emplace(edge_key(f.points[k], f.points[(k + 1) % 3]), 0u);
                if (!found.value)
                    return false;
                ++*found.value;
                double u[3], v[3];
                for (int c = 0; c < 3; ++c) {
                    u[c] = corners_[f.points[(k + 1) % 3]].at[c] - corners_[f.points[k]].at[c];
                    v[c] = corners_[f.points[(k + 2) % 3]].at[c] - corners_[f.points[k]].at[c];
                }
                const double cosine = dot(u, v) / std::sqrt(dot(u, u) * dot(v, v));
                around[f.points[k]] += std::acos(std::clamp(cosine, -1.0, 1.0)) * 180.0 / 3.14159265358979323846;
            }
        for (uint32_t i = 0; i < corners; ++i)
            if (around[i] == 0.0 || !(around[i] < o_.sharp_angle))
                sharp_.points[i] = 0;
        for (const Face& f : faces_)
            for (int k = 0; k < 3; ++k) {
                const uint32_t a = f.points[k], b = f.points[(k + 1) % 3];
                if (*uses.find(edge_key(a, b)) != 2)
                    sharp_.points[a] = sharp_.points[b] = 0;
            }
        if (!o_.sharp_faces)
            return true;
        Vector<uint8_t> tips;
        if (!tips.assign(sharp_.points.data(), corners))
            return false;
        for (const Face& f : faces_)
            if (tips[f.points[0]] || tips[f.points[1]] || tips[f.points[2]])
                for (int k = 0; k < 3; ++k) {
                    sharp_.points[f.points[k]] = 1;
                    if (!sharp_.edges.insert(edge_key(f.points[k], f.points[(k + 1) % 3]), uint8_t{1}).value)
                        return false;
                }
        return true;
    }

    // The new faces, each new point's weights of the corners, and its place and normal in the rest pose.
    bool shape() {
        const auto corners = static_cast<uint32_t>(corners_.size());
        Matrix rounded, cage;
        if (!find_sharp() || !push_out(faces_, corners, sharp_, o_.cage_passes, o_.cage_amount, cage) ||
            !loop(faces_, corners, sharp_, o_.steps, out_faces_, rounded) ||
            !multiply(rounded, rounded.rows(), cage, corners, weights_))
            return false;

        // Each connected piece's winding, by the normals its corners had: a mirrored node's piece is wound the other
        // way.
        Vector<uint32_t> up;
        Vector<double> agree;
        if (!up.resize(corners) || !agree.resize(corners, 0.0))
            return false;
        for (uint32_t i = 0; i < corners; ++i)
            up[i] = i;
        for (const Face& f : faces_)
            for (int k = 1; k < 3; ++k)
                up[root_of(up, f.points[k])] = root_of(up, f.points[0]);
        for (const Face& f : faces_) {
            double normal[3];
            cross_of(corners_[f.points[0]], corners_[f.points[1]], corners_[f.points[2]], normal);
            for (uint32_t p : f.points)
                agree[root_of(up, f.points[0])] += dot(normal, facing_[p].at);
        }

        const uint32_t points = weights_.rows();
        Vector<Point> place;
        if (!place.resize(points) || !normals_.resize(points))
            return false;
        for (uint32_t i = 0; i < points; ++i)
            for (uint32_t k = weights_.starts[i]; k < weights_.starts[i + 1]; ++k)
                for (int c = 0; c < 3; ++c)
                    place[i].at[c] += weights_.entries[k].weight * corners_[weights_.entries[k].column].at[c];
        for (size_t i = 0; i < out_faces_.size(); ++i) {
            const Face& f = out_faces_[i];
            const Face& from = faces_[i >> (2 * o_.steps)]; // each face's new ones are together
            const double turn = agree[root_of(up, from.points[0])] < 0.0 ? -1.0 : 1.0;
            double normal[3];
            cross_of(place[f.points[0]], place[f.points[1]], place[f.points[2]], normal);
            for (uint32_t p : f.points)
                for (int c = 0; c < 3; ++c)
                    normals_[p].at[c] += turn * normal[c];
        }
        for (Point& n : normals_) {
            const double length = std::sqrt(dot(n.at, n.at));
            for (double& c : n.at)
                c = length > 0.0 ? c / length : 0.0;
        }
        return true;
    }

    // Point's parts, its strongest joints' alone, into parts; its normal in each joint's space where normal is set.
    bool point_parts(uint32_t point, bool normal, Vector<Part>& parts) {
        sums_.clear();
        for (uint32_t i = weights_.starts[point]; i < weights_.starts[point + 1]; ++i) {
            const Entry& e = weights_.entries[i];
            const Vertex& v = m_.vertices[source_[e.column]];
            const double scale = scale_of(v);
            for (uint32_t k = 0; k < v.part_count; ++k) {
                const Part& part = m_.parts[v.first_part + k];
                if (part.joint >= m_.nodes.size())
                    continue;
                JointSum* sum = nullptr;
                for (JointSum& j : sums_)
                    if (j.joint == part.joint)
                        sum = &j;
                if (!sum) {
                    if (!sums_.push_back(JointSum{part.joint, 0.0, 0.0, {}}))
                        return false;
                    sum = &sums_.back();
                }
                const double w = e.weight * scale * part.weight;
                sum->weight += w;
                sum->strength += std::fabs(w);
                for (int c = 0; c < 3; ++c)
                    sum->moment[c] += w * part.position[c];
            }
        }
        std::sort(sums_.begin(), sums_.end(), [](const JointSum& a, const JointSum& b) {
            return a.strength != b.strength ? a.strength > b.strength : a.joint < b.joint;
        });
        // The strongest joints, and one more while what is kept sums to no weight to scale by.
        size_t kept = std::min<size_t>(sums_.size(), o_.max_joints);
        double total = 0.0;
        for (size_t i = 0; i < kept; ++i)
            total += sums_[i].weight;
        while (!(total > 0.1) && kept < sums_.size())
            total += sums_[kept++].weight;
        for (size_t i = 0; i < kept; ++i) {
            const JointSum& j = sums_[i];
            Part part;
            part.joint = j.joint;
            if (normal) {
                sl_mat34 inverse;
                double n[3] = {};
                if (invert(rest_[j.joint], inverse))
                    rotate(inverse, normals_[point].at, n);
                const double length = std::sqrt(dot(n, n));
                for (int c = 0; c < 3 && length > 0.0; ++c)
                    part.normal[c] = static_cast<float>(n[c] / length);
            }
            // The corners' weights may cancel and leave a joint no weight but a pull: a weight and one that takes it
            // back, at the joint's origin, hold it.
            const double w = j.weight / total, least = 1.0 / 256.0;
            const double pull = std::fabs(j.moment[0]) + std::fabs(j.moment[1]) + std::fabs(j.moment[2]);
            if (std::fabs(w) < least && pull < 1e-6 && std::fabs(w) < 1e-9)
                continue;
            const double held = std::fabs(w) < least ? least : w;
            part.weight = static_cast<float>(held);
            for (int c = 0; c < 3; ++c)
                part.position[c] = static_cast<float>(j.moment[c] / total / held);
            if (!parts.push_back(part))
                return false;
            if (held != w) {
                part.weight = static_cast<float>(w - held);
                part.position[0] = part.position[1] = part.position[2] = 0.0f;
                if (!parts.push_back(part))
                    return false;
            }
        }
        return true;
    }

    // The value of the point's heaviest corner, which a list's write reaches.
    uint32_t value_of(uint32_t point) const {
        uint32_t value = 0;
        double most = -1.0;
        for (uint32_t i = weights_.starts[point]; i < weights_.starts[point + 1]; ++i)
            if (std::fabs(weights_.entries[i].weight) > most) {
                most = std::fabs(weights_.entries[i].weight);
                value = m_.vertices[source_[weights_.entries[i].column]].value;
            }
        return value;
    }

    bool write() {
        Vector<Vertex> vertices;
        Vector<Part> parts;
        Vector<uint32_t> indices, maps, local;
        Vector<Section> sections;
        if (!sections.assign(m_.sections.data(), m_.sections.size()) || !local.resize(m_.nodes.size(), none))
            return false;
        uint32_t termed = 0;
        size_t face = 0;
        for (uint32_t at = 0; at < sections.size(); ++at) {
            const Section& from = m_.sections[at];
            Section& s = sections[at];
            s.first_vertex = static_cast<uint32_t>(vertices.size());
            s.first_index = static_cast<uint32_t>(indices.size());
            s.first_joint = static_cast<uint32_t>(maps.size());
            if (!rounds(from)) {
                for (uint32_t i = 0; i < from.vertex_count; ++i) {
                    Vertex v = m_.vertices[from.first_vertex + i];
                    const uint32_t first = v.first_part;
                    v.first_part = static_cast<uint32_t>(parts.size());
                    for (uint32_t k = 0; k < v.part_count; ++k)
                        if (!parts.push_back(m_.parts[first + k]))
                            return false;
                    termed += !(from.bits & strip_cpu) && !rigid(parts.data(), v) ? 1u : 0u;
                    if (!vertices.push_back(v))
                        return false;
                }
                for (uint32_t i = 0; i < from.index_count; ++i)
                    if (!indices.push_back(m_.indices[from.first_index + i]))
                        return false;
                for (uint32_t i = 0; i < from.joint_count; ++i)
                    if (!maps.push_back(m_.joint_maps[from.first_joint + i]))
                        return false;
                continue;
            }
            const bool normal = needs_normal(from.path, from.bits);
            s.vertex_count = s.index_count = 0;
            HashMap<OutKey, uint32_t> made;
            for (; face < out_faces_.size() && out_faces_[face].section == at; ++face) {
                const Face& f = out_faces_[face];
                for (int k = 0; k < 3; ++k) {
                    Vertex v;
                    for (int c = 0; c < 4; ++c)
                        v.colour[c] = static_cast<uint8_t>(f.colour[k][c] + 0.5f);
                    std::memcpy(v.uv, f.uv[k], sizeof v.uv);
                    uint32_t colour;
                    std::memcpy(&colour, v.colour, sizeof colour);
                    const auto found = made.try_emplace(
                        OutKey{f.points[k], colour, float_word(v.uv[0]), float_word(v.uv[1])}, s.vertex_count);
                    if (!found.value)
                        return false;
                    if (found.inserted) {
                        v.value = value_of(f.points[k]);
                        v.first_part = static_cast<uint32_t>(parts.size());
                        if (!point_parts(f.points[k], normal, parts))
                            return false;
                        v.part_count = static_cast<uint32_t>(parts.size()) - v.first_part;
                        for (uint32_t p = v.first_part; p < parts.size(); ++p)
                            if (local[parts[p].joint] == none) {
                                local[parts[p].joint] = 0;
                                if (!maps.push_back(parts[p].joint))
                                    return false;
                            }
                        termed += rigid(parts.data(), v) ? 0u : 1u;
                        if (!vertices.push_back(v))
                            return false;
                        ++s.vertex_count;
                    }
                    if (!indices.push_back(*found.value))
                        return false;
                    ++s.index_count;
                }
            }
            s.joint_count = static_cast<uint32_t>(maps.size()) - s.first_joint;
            for (uint32_t i = s.first_joint; i < maps.size(); ++i)
                local[maps[i]] = none;
            if (s.joint_count > section_joint_limit)
                too_many_joints_ = true;
        }
        if (too_many_joints_)
            return true;
        m_.sections.swap(sections);
        m_.vertices.swap(vertices);
        m_.parts.swap(parts);
        m_.indices.swap(indices);
        m_.joint_maps.swap(maps);
        m_.counts.vertices = static_cast<uint32_t>(m_.vertices.size());
        m_.counts.triangles = static_cast<uint32_t>(m_.indices.size() / 3);
        m_.counts.term_vertices = termed;
        m_.flags |= smoothed_flag;
        uint64_t key = hash_combine(m_.key, 0x534D4F4F5448u); // "SMOOTH"
        for (uint32_t v : {o_.steps, o_.cage_passes, float_word(o_.cage_amount), o_.max_joints,
                           float_word(o_.sharp_angle), o_.sharp_faces})
            key = hash_combine(key, v);
        m_.key = key;
        return true;
    }

    sl_ninja_model& m_;
    const sl_ninja_smooth& o_;
    bool failed_ = false;
    bool too_many_joints_ = false; // a section past what a draw holds: the model is left as it was
    Vector<sl_mat34> rest_;
    Vector<uint32_t> corner_of_; // per vertex
    Vector<Point> corners_, facing_;
    Vector<uint32_t> source_; // per corner: the vertex it moves as
    Vector<Face> faces_, out_faces_;
    Sharp sharp_;
    Matrix weights_;
    Vector<Point> normals_;
    Vector<JointSum> sums_;
};

} // namespace

Smoothed smooth_model(sl_ninja_model& model, const sl_ninja_smooth& options) {
    const Smoothed result = Rounder(model, options).run();
    return result == Smoothed::done && !(model.flags & smoothed_flag) ? Smoothed::left : result;
}

} // namespace sonar::ninja
