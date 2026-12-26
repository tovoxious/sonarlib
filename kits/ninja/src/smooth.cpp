// SPDX-License-Identifier: GPL-3.0-or-later
// Loop subdivision is linear: each new point is a weighted sum of the points before it, by weights the surface's
// connections alone give. So the weights of the original corners are worked out once, and each new point becomes the
// same sum of the corners' parts, which each joint then moves as it moves the corners: rounding and posing come to the
// same in either order. The rest pose only says which corners meet, and what the normals are.
#include "smooth.hpp"
#include "morph.hpp"

#include <sonar/base/hash.hpp>
#include <sonar/base/hash_map.hpp>

#include <algorithm>
#include <cmath>
#include <cstring>

namespace sonar::ninja {
namespace {

constexpr float weld_distance = 0.012f;       // corners nearer than this in the rest pose are one
constexpr double cell = 0.015;                // the weld's grid, whose neighbours a corner searches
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
    uint32_t normals[3] = {}; // once shaped: into the normals
    uint32_t section;
    float uv[3][2];
    float colour[3][4];
};

struct Edge {
    uint32_t a, b;
    uint32_t opposite[2];
    uint32_t faces = 0;
    uint8_t sharp = 0; // Sharp's
    bool border() const { return faces != 2; }
};

// What stays sharp: points that keep their place, those after the vector's end not among them, and edges, by
// edge_key, that take a border's rule: sharp, or crisp, whose sides are shaded apart.
constexpr uint8_t edge_sharp = 1, edge_crisp = 2;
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
            const uint8_t* held = found.inserted ? sharp.edges.find(edge_key(a, b)) : nullptr;
            if (!found.value ||
                (found.inserted &&
                 !edges.push_back(Edge{std::min(a, b), std::max(a, b), {}, 0, held ? *held : uint8_t{0}})))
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
            if (edges[i].sharp && !still.edges.insert(edge_key(end, points + i), edges[i].sharp).value)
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

// steps steps of faces: the last faces, every point's weights of the first points, and what is sharp among the last.
bool loop(const Vector<Face>& faces, uint32_t points, const Sharp& sharp, uint32_t steps, Vector<Face>& out,
          Matrix& weights, Sharp* last = nullptr) {
    Vector<Face> now;
    Sharp held[2];
    if (!now.assign(faces.data(), faces.size()))
        return false;
    for (uint32_t s = 0; s < steps; ++s) {
        Vector<Face> next;
        Matrix step;
        Sharp& still = last && s + 1 == steps ? *last : held[(s + 1) % 2];
        still.points.clear();
        still.edges.clear();
        if (!subdivide(now, s == 0 ? points : weights.rows(), s == 0 ? sharp : held[s % 2], next, still, step))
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
    uint32_t point, normal, colour, s, t;
    bool operator==(const OutKey&) const = default;
};

uint32_t float_word(float f) {
    uint32_t u;
    std::memcpy(&u, &f, sizeof u);
    return u;
}

// The fur at one new point: how long, and which way it stands and leans.
struct Hair {
    double share = 0.0;
    Point out, lay;
};
constexpr double hair_stand = 0.8;   // how far out a hair's tip is, of its length
constexpr double least_share = 0.03; // less is no fur
constexpr double thin_share = 0.2;   // below it the hairs thin out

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
        if (!slide_skins() || !find_pieces() || !shape() || !comb() || !add_linings() || !add_pieces() || !write())
            return invalid_ ? Smoothed::invalid : Smoothed::out_of_memory;
        return Smoothed::done;
    }

    bool corners(Vector<float>& points, Vector<uint32_t>& triangles) {
        if (!takes_all() || failed_ || !weld() || !gather_faces())
            return false;
        for (const Point& p : corners_)
            for (double c : p.at)
                if (!points.push_back(static_cast<float>(c)))
                    return false;
        for (const Face& f : faces_)
            for (uint32_t p : f.points)
                if (!triangles.push_back(p))
                    return false;
        return true;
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

    // The corners' skins put where the options say, and which corners' faces they light.
    bool slide_skins() {
        Vector<uint32_t> skin_of;
        if (!skin_of.resize(corners_.size(), none) || !light_of_.resize(corners_.size(), none))
            return false;
        for (uint32_t i = 0; i < o_.skin_count; ++i) {
            if (o_.skins[i].corner >= corners_.size() || skin_of[o_.skins[i].corner] != none)
                return refuse();
            skin_of[o_.skins[i].corner] = i;
        }
        for (uint32_t i = 0; i < o_.blunt_count; ++i)
            if (o_.blunts[i] >= corners_.size())
                return refuse();
        for (uint32_t i = 0; i < o_.light_count; ++i) {
            if (o_.lights[i].corner >= corners_.size() || light_of_[o_.lights[i].corner] != none)
                return refuse();
            light_of_[o_.lights[i].corner] = i;
        }
        for (Face& f : faces_)
            for (int k = 0; k < 3; ++k)
                for (int c = 0; c < 2 && skin_of[f.points[k]] != none; ++c)
                    f.uv[k][c] += o_.skins[skin_of[f.points[k]]].by[c];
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
        for (uint32_t i = 0; i < o_.crisp_edge_count; ++i)
            if (!sharp_.edges.insert(edge_key(o_.crisp_edges[2 * i], o_.crisp_edges[2 * i + 1]), edge_crisp).value)
                return false;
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
        for (uint32_t i = 0; i < o_.blunt_count; ++i)
            sharp_.points[o_.blunts[i]] = 0;
        if (!o_.sharp_faces)
            return true;
        Vector<uint8_t> tips;
        if (!tips.assign(sharp_.points.data(), corners))
            return false;
        for (const Face& f : faces_)
            if (tips[f.points[0]] || tips[f.points[1]] || tips[f.points[2]])
                for (int k = 0; k < 3; ++k) {
                    sharp_.points[f.points[k]] = 1;
                    if (!sharp_.edges.try_emplace(edge_key(f.points[k], f.points[(k + 1) % 3]), edge_sharp).value)
                        return false;
                }
        return true;
    }

    // Each connected piece, its winding by the normals its corners had (a mirrored node's piece is wound the other
    // way), and the faces of those the options keep or put another in place of taken out of faces_.
    bool find_pieces() {
        const auto corners = static_cast<uint32_t>(corners_.size());
        if (!up_.resize(corners) || !agree_.resize(corners, 0.0) || !piece_of_.resize(corners, none) ||
            !piece_faces_.resize(o_.piece_count))
            return false;
        for (uint32_t i = 0; i < corners; ++i)
            up_[i] = i;
        for (const Face& f : faces_)
            for (int k = 1; k < 3; ++k)
                up_[root_of(up_, f.points[k])] = root_of(up_, f.points[0]);
        for (const Face& f : faces_) {
            double normal[3];
            cross_of(corners_[f.points[0]], corners_[f.points[1]], corners_[f.points[2]], normal);
            for (uint32_t p : f.points)
                agree_[root_of(up_, f.points[0])] += dot(normal, facing_[p].at);
        }
        for (uint32_t i = 0; i < 2 * o_.crisp_edge_count; ++i)
            if (o_.crisp_edges[i] >= corners)
                return refuse();
        if (o_.piece_count == 0)
            return true;
        for (uint32_t i = 0; i < o_.piece_count; ++i) {
            if (o_.pieces[i].corner >= corners)
                return refuse();
            uint32_t& piece = piece_of_[root_of(up_, o_.pieces[i].corner)];
            if (piece != none)
                return refuse();
            piece = i;
        }
        Vector<Face> rounded;
        for (const Face& f : faces_) {
            const uint32_t piece = piece_of_[root_of(up_, f.points[0])];
            if (!(piece == none ? rounded : piece_faces_[piece]).push_back(f))
                return false;
        }
        faces_.swap(rounded);
        for (const Vector<Face>& f : piece_faces_)
            if (f.empty())
                return refuse();
        return true;
    }
    bool refuse() {
        invalid_ = true;
        return false;
    }

    // The new faces, each new point's weights of the corners, and its normals in the rest pose.
    bool shape() {
        const auto corners = static_cast<uint32_t>(corners_.size());
        Matrix rounded, cage;
        Sharp last;
        if (!find_sharp() || !push_out(faces_, corners, sharp_, o_.cage_passes, o_.cage_amount, cage) ||
            !loop(faces_, corners, sharp_, o_.steps, out_faces_, rounded, &last) ||
            !multiply(rounded, rounded.rows(), cage, corners, weights_) || (o_.move_count != 0 && !move_corners()) ||
            (o_.smooth_texcoords && !faces_.empty() && !shape_texcoords()) || !split_normals(last))
            return false;

        const uint32_t points = weights_.rows();
        Vector<Point> place;
        if (!place.resize(points))
            return false;
        for (uint32_t i = 0; i < points; ++i)
            for (uint32_t k = weights_.starts[i]; k < weights_.starts[i + 1]; ++k)
                for (int c = 0; c < 3; ++c)
                    place[i].at[c] += weights_.entries[k].weight * corners_[weights_.entries[k].column].at[c];
        for (size_t i = 0; i < out_faces_.size(); ++i) {
            const Face& f = out_faces_[i];
            const Face& from = faces_[i >> (2 * o_.steps)]; // each face's new ones are together
            const double turn = turn_of(from);
            double normal[3];
            cross_of(place[f.points[0]], place[f.points[1]], place[f.points[2]], normal);
            for (double& c : normal)
                c *= turn;
            const double size = std::sqrt(dot(normal, normal));
            for (uint32_t p : from.points)
                for (int c = 0; c < 3 && light_of_[p] != none; ++c)
                    normal[c] += size * o_.lights[light_of_[p]].towards[c];
            for (uint32_t p : f.normals)
                for (int c = 0; c < 3; ++c)
                    normals_[p].at[c] += normal[c];
        }
        for (Point& n : normals_)
            make_unit(n);
        return true;
    }
    double turn_of(const Face& f) { return agree_[root_of(up_, f.points[0])] < 0.0 ? -1.0 : 1.0; }
    static void make_unit(Point& n) {
        const double length = std::sqrt(dot(n.at, n.at));
        for (double& c : n.at)
            c = length > 0.0 ? c / length : 0.0;
    }

    // The new faces' normals' places: one a point, but at a crisp edge one for each of the sides the crisp edges part
    // the point's faces into.
    bool split_normals(const Sharp& last) {
        const uint32_t points = weights_.rows();
        for (Face& f : out_faces_)
            for (int k = 0; k < 3; ++k)
                f.normals[k] = f.points[k];
        if (!normals_.resize(points))
            return false;
        if (o_.crisp_edge_count == 0)
            return true;
        const auto is_crisp = [&](uint32_t a, uint32_t b) {
            const uint8_t* e = last.edges.find(edge_key(a, b));
            return e && *e == edge_crisp;
        };
        const auto faces = static_cast<uint32_t>(out_faces_.size());
        Vector<uint8_t> touched;
        Vector<uint32_t> side, normal; // per face corner: towards its side's root; per root: its normal
        HashMap<uint64_t, uint32_t> first;
        if (!touched.resize(points, uint8_t{0}) || !side.resize(size_t{faces} * 3) ||
            !normal.resize(size_t{faces} * 3, none))
            return false;
        for (uint32_t i = 0; i < faces * 3; ++i)
            side[i] = i;
        for (const Face& f : out_faces_)
            for (int k = 0; k < 3; ++k)
                if (is_crisp(f.points[k], f.points[(k + 1) % 3]))
                    touched[f.points[k]] = touched[f.points[(k + 1) % 3]] = 1;
        for (uint32_t i = 0; i < faces; ++i)
            for (uint32_t k = 0; k < 3; ++k) {
                const uint32_t n = (k + 1) % 3, a = out_faces_[i].points[k], b = out_faces_[i].points[n];
                if (!(touched[a] || touched[b]) || is_crisp(a, b))
                    continue;
                const auto found = first.try_emplace(edge_key(a, b), 3 * i + k);
                if (!found.value)
                    return false;
                if (found.inserted)
                    continue;
                const uint32_t j = *found.value / 3, m = *found.value % 3;
                const uint32_t ja = 3 * j + m, jb = 3 * j + (m + 1) % 3; // the other face's ends of the edge
                const bool same = out_faces_[j].points[m] == a;
                side[root_of(side, 3 * i + k)] = root_of(side, same ? ja : jb);
                side[root_of(side, 3 * i + n)] = root_of(side, same ? jb : ja);
            }
        for (uint32_t i = 0; i < faces; ++i)
            for (uint32_t k = 0; k < 3; ++k) {
                if (!touched[out_faces_[i].points[k]])
                    continue;
                uint32_t& at = normal[root_of(side, 3 * i + k)];
                if (at == none) {
                    at = static_cast<uint32_t>(normals_.size());
                    if (!normals_.push_back(Point{}))
                        return false;
                }
                out_faces_[i].normals[k] = at;
            }
        return true;
    }

    // The new faces' texture coordinates rounded off as the surface is. In the picture's plane, a corner is one for
    // each texture and coordinates it has; an edge of one face there, or where the picture turns over, is a seam,
    // which stays straight, and a sharp edge of the surface is one of the picture.
    bool shape_texcoords() {
        struct TexKey {
            uint32_t corner, texture, s, t;
            bool operator==(const TexKey&) const = default;
        };
        struct TexEdge {
            uint32_t faces = 0;
            int turn = 0;
            bool seam = false;
        };
        HashMap<TexKey, uint32_t> at;
        HashMap<uint64_t, TexEdge> edges;
        Vector<Face> flat, out;
        Vector<Point> coords;
        Sharp sharp;
        if (!flat.assign(faces_.data(), faces_.size()))
            return false;
        for (Face& f : flat) {
            const auto texture = static_cast<uint32_t>(m_.sections[f.section].texture);
            for (int k = 0; k < 3; ++k) {
                const auto found = at.try_emplace(
                    TexKey{f.points[k], texture, float_word(f.uv[k][0] + 0.0f), float_word(f.uv[k][1] + 0.0f)},
                    static_cast<uint32_t>(coords.size()));
                Point p;
                p.at[0] = f.uv[k][0];
                p.at[1] = f.uv[k][1];
                if (!found.value || (found.inserted && !coords.push_back(p)))
                    return false;
                f.points[k] = *found.value;
            }
            const Point &a = coords[f.points[0]], &b = coords[f.points[1]], &c = coords[f.points[2]];
            const double area = (b.at[0] - a.at[0]) * (c.at[1] - a.at[1]) - (b.at[1] - a.at[1]) * (c.at[0] - a.at[0]);
            const int turn = area > 0.0 ? 1 : area < 0.0 ? -1 : 0;
            for (int k = 0; k < 3; ++k) {
                const auto found = edges.try_emplace(edge_key(f.points[k], f.points[(k + 1) % 3]), TexEdge{});
                if (!found.value)
                    return false;
                TexEdge& e = *found.value;
                e.seam = e.seam || (e.faces != 0 && e.turn != turn);
                e.turn = turn;
                ++e.faces;
            }
        }
        const auto count = static_cast<uint32_t>(coords.size());
        if (!sharp.points.resize(count, uint8_t{0}))
            return false;
        for (size_t i = 0; i < flat.size(); ++i)
            for (int k = 0; k < 3; ++k) {
                const uint32_t a = flat[i].points[k], b = flat[i].points[(k + 1) % 3];
                const TexEdge& e = *edges.find(edge_key(a, b));
                const bool seam = e.seam || e.faces != 2;
                if (seam)
                    sharp.points[a] = sharp.points[b] = 1;
                if ((seam || sharp_.edges.contains(edge_key(faces_[i].points[k], faces_[i].points[(k + 1) % 3]))) &&
                    !sharp.edges.try_emplace(edge_key(a, b), edge_sharp).value)
                    return false;
            }
        Matrix cage, rounded, weights;
        if (!push_out(flat, count, sharp, o_.cage_passes, o_.cage_amount, cage) ||
            !loop(flat, count, sharp, o_.steps, out, rounded) ||
            !multiply(rounded, rounded.rows(), cage, count, weights))
            return false;
        for (size_t i = 0; i < out.size(); ++i)
            for (int k = 0; k < 3; ++k) {
                double uv[2] = {};
                const uint32_t p = out[i].points[k];
                for (uint32_t x = weights.starts[p]; x < weights.starts[p + 1]; ++x)
                    for (int c = 0; c < 2; ++c)
                        uv[c] += weights.entries[x].weight * coords[weights.entries[x].column].at[c];
                for (int c = 0; c < 2; ++c)
                    out_faces_[i].uv[k][c] = static_cast<float>(uv[c]);
            }
        return true;
    }

    // The inverse of how a piece's corners spread about their middle; false where they are in one plane.
    bool spread_of(const Vector<uint32_t>& own, const Point& middle, double (&inverse)[3][3]) const {
        double spread[3][3] = {};
        for (uint32_t p : own)
            for (int r = 0; r < 3; ++r)
                for (int c = 0; c < 3; ++c)
                    spread[r][c] += (corners_[p].at[r] - middle.at[r]) * (corners_[p].at[c] - middle.at[c]);
        for (int r = 0; r < 3; ++r)
            for (int c = 0; c < 3; ++c) {
                const int r1 = (c + 1) % 3, r2 = (c + 2) % 3, c1 = (r + 1) % 3, c2 = (r + 2) % 3;
                inverse[r][c] = spread[r1][c1] * spread[r2][c2] - spread[r1][c2] * spread[r2][c1];
            }
        const double volume =
            spread[0][0] * inverse[0][0] + spread[0][1] * inverse[1][0] + spread[0][2] * inverse[2][0];
        const double size = spread[0][0] + spread[1][1] + spread[2][2];
        for (auto& row : inverse)
            for (double& c : row)
                c /= volume;
        return volume > 1e-7 * size * size * size; // not in one plane, or nearly
    }

    // The options' moves, into weights_: a moved corner is itself and the sum of its piece's corners whose weights are
    // the least, sum to 0 and give the way it goes, so that it follows their nodes as add_other's vertices do.
    bool move_corners() {
        const auto corners = static_cast<uint32_t>(corners_.size());
        Vector<uint32_t> move_of;
        if (!move_of.resize(corners, none))
            return false;
        for (uint32_t i = 0; i < o_.move_count; ++i) {
            const uint32_t corner = o_.moves[i].corner;
            if (corner >= corners || move_of[corner] != none || piece_of_[root_of(up_, corner)] != none)
                return refuse();
            move_of[corner] = i;
        }
        Matrix moved, product;
        if (!moved.begin())
            return false;
        for (uint32_t i = 0; i < corners; ++i) {
            if (move_of[i] == none) {
                if (!moved.entries.push_back(Entry{i, 1.0}) || !moved.end_row())
                    return false;
                continue;
            }
            Vector<uint32_t> own;
            Point middle;
            for (uint32_t p = 0; p < corners; ++p) {
                if (root_of(up_, p) != root_of(up_, i))
                    continue;
                if (!own.push_back(p))
                    return false;
                for (int c = 0; c < 3; ++c)
                    middle.at[c] += corners_[p].at[c];
            }
            for (double& c : middle.at)
                c /= static_cast<double>(own.size());
            double inverse[3][3], by[3] = {};
            if (!spread_of(own, middle, inverse))
                return refuse();
            for (int r = 0; r < 3; ++r)
                for (int c = 0; c < 3; ++c)
                    by[r] += inverse[r][c] * o_.moves[move_of[i]].by[c];
            for (uint32_t p : own) {
                double w = p == i ? 1.0 : 0.0;
                for (int c = 0; c < 3; ++c)
                    w += by[c] * (corners_[p].at[c] - middle.at[c]);
                if (!moved.entries.push_back(Entry{p, w}))
                    return false;
            }
            if (!moved.end_row())
                return false;
        }
        if (!multiply(weights_, weights_.rows(), moved, corners, product))
            return false;
        weights_ = std::move(product);
        return true;
    }

    // How long the fur is at each new point and which way it stands and lies, in the rest pose; the faces it grows on
    // are those there are now.
    bool comb() {
        const sl_ninja_smooth_fur* fur = o_.fur;
        if (!fur)
            return true;
        Vector<double> given;
        if (!given.resize(corners_.size(), -1.0) || !hairs_.resize(weights_.rows()))
            return false;
        for (uint32_t i = 0; i < fur->hair_count; ++i) {
            const sl_ninja_smooth_hair& h = fur->hairs[i];
            if (h.corner >= corners_.size() || given[h.corner] >= 0.0)
                return refuse();
            given[h.corner] = double{h.share};
        }
        furred_faces_ = out_faces_.size();
        for (const Face& f : out_faces_)
            for (int k = 0; k < 3; ++k)
                for (int c = 0; c < 3; ++c)
                    hairs_[f.points[k]].out.at[c] += normals_[f.normals[k]].at[c];
        for (uint32_t p = 0; p < hairs_.size(); ++p) {
            Hair& h = hairs_[p];
            for (uint32_t i = weights_.starts[p]; i < weights_.starts[p + 1]; ++i)
                h.share += weights_.entries[i].weight * std::max(given[weights_.entries[i].column], 0.0);
            h.share = std::clamp(h.share, 0.0, 1.0);
            make_unit(h.out);
            double along = 0.0, length = 0.0;
            for (int c = 0; c < 3; ++c)
                along += double{fur->lay[c]} * h.out.at[c];
            for (int c = 0; c < 3; ++c) {
                h.lay.at[c] = double{fur->lay[c]} - along * h.out.at[c];
                length += h.lay.at[c] * h.lay.at[c];
            }
            // Where the lay points nearly out of the surface it says little, and the hair stands.
            const double whole = std::sqrt(double{fur->lay[0]} * fur->lay[0] + double{fur->lay[1]} * fur->lay[1] +
                                           double{fur->lay[2]} * fur->lay[2]);
            for (double& c : h.lay.at)
                c = whole > 0.0 ? c / std::max(std::sqrt(length), 0.32 * whole) : 0.0;
        }
        return true;
    }

    // The surfaces' linings: each new point again, further in along its normal by the least change of its weights that
    // puts it there, as add_other's, and the faces turned over.
    bool add_linings() {
        const size_t faces = out_faces_.size();
        const auto points = weights_.rows();
        Vector<uint32_t> roots;
        for (uint32_t i = 0; i < o_.lining_count; ++i) {
            if (o_.linings[i].corner >= corners_.size())
                return refuse();
            const uint32_t root = root_of(up_, o_.linings[i].corner);
            for (uint32_t r : roots)
                if (r == root)
                    return refuse();
            if (!roots.push_back(root))
                return false;
            const float* facing = o_.linings[i].facing;
            const bool given = facing[0] != 0.0f || facing[1] != 0.0f || facing[2] != 0.0f;
            Vector<uint32_t> own, made, turned;
            Point middle;
            for (uint32_t p = 0; p < corners_.size(); ++p) {
                if (root_of(up_, p) != root)
                    continue;
                if (!own.push_back(p))
                    return false;
                for (int c = 0; c < 3; ++c)
                    middle.at[c] += corners_[p].at[c];
            }
            for (double& c : middle.at)
                c /= static_cast<double>(own.size());
            double inverse[3][3];
            if (!spread_of(own, middle, inverse))
                return refuse();
            if (!made.resize(points, none) || !turned.resize(normals_.size(), none))
                return false;
            // Each point goes in along the sum of its faces' normals, both sides' at a crisp edge.
            Vector<Point> in;
            if (!in.resize(points))
                return false;
            bool any = false;
            for (size_t f = 0; f < faces; ++f)
                if (root_of(up_, faces_[f >> (2 * o_.steps)].points[0]) == root) {
                    any = true;
                    for (int k = 0; k < 3; ++k)
                        for (int c = 0; c < 3; ++c)
                            in[out_faces_[f].points[k]].at[c] += normals_[out_faces_[f].normals[k]].at[c];
                }
            if (!any) // a piece that is not rounded off
                return refuse();
            for (size_t at = 0; at < faces; ++at) {
                if (root_of(up_, faces_[at >> (2 * o_.steps)].points[0]) != root)
                    continue;
                Face f = out_faces_[at];
                for (int k = 0; k < 3; ++k) {
                    uint32_t& p = made[f.points[k]];
                    if (p == none) {
                        make_unit(in[f.points[k]]);
                        p = weights_.rows();
                        if (!add_inner(f.points[k], in[f.points[k]], o_.linings[i].depth, own, middle, inverse))
                            return false;
                    }
                    uint32_t& n = turned[f.normals[k]];
                    if (n == none) {
                        n = static_cast<uint32_t>(normals_.size());
                        Point back;
                        for (int c = 0; c < 3; ++c)
                            back.at[c] = given ? double{o_.linings[i].facing[c]} : -normals_[f.normals[k]].at[c];
                        make_unit(back);
                        if (!normals_.push_back(back))
                            return false;
                    }
                    f.points[k] = p;
                    f.normals[k] = n;
                }
                std::swap(f.points[1], f.points[2]);
                std::swap(f.normals[1], f.normals[2]);
                for (int c = 0; c < 2; ++c)
                    std::swap(f.uv[1][c], f.uv[2][c]);
                for (int c = 0; c < 4; ++c)
                    std::swap(f.colour[1][c], f.colour[2][c]);
                if (!out_faces_.push_back(f))
                    return false;
            }
        }
        return true;
    }

    // Point again, depth against normal from it, as a new row of weights.
    bool add_inner(uint32_t point, const Point& normal, double depth, const Vector<uint32_t>& own, const Point& middle,
                   const double (&inverse)[3][3]) {
        double by[3] = {};
        for (int r = 0; r < 3; ++r)
            for (int c = 0; c < 3; ++c)
                by[r] -= inverse[r][c] * normal.at[c] * depth;
        const uint32_t first = weights_.starts[point], last = weights_.starts[point + 1];
        for (uint32_t p : own) {
            double w = 0.0;
            for (int c = 0; c < 3; ++c)
                w += by[c] * (corners_[p].at[c] - middle.at[c]);
            for (uint32_t k = first; k < last; ++k)
                if (weights_.entries[k].column == p)
                    w += weights_.entries[k].weight;
            if (!weights_.entries.push_back(Entry{p, w}))
                return false;
        }
        return weights_.end_row();
    }

    // The pieces that are not rounded off, after the others' new faces.
    bool add_pieces() {
        for (uint32_t i = 0; i < o_.piece_count; ++i) {
            // Its corners, each once, and their middle.
            Vector<uint32_t> own, made; // per corner: its new point
            if (!made.resize(corners_.size(), none))
                return false;
            Point middle;
            for (const Face& f : piece_faces_[i])
                for (uint32_t p : f.points)
                    if (made[p] == none) {
                        made[p] = 0;
                        if (!own.push_back(p))
                            return false;
                        for (int c = 0; c < 3; ++c)
                            middle.at[c] += corners_[p].at[c];
                    }
            for (double& c : middle.at)
                c /= static_cast<double>(own.size());
            if (!(o_.pieces[i].positions ? add_other(o_.pieces[i], piece_faces_[i], own, middle)
                                         : add_flat(o_.pieces[i], piece_faces_[i], own, made)))
                return false;
        }
        return true;
    }

    bool add_flat(const sl_ninja_smooth_piece& piece, const Vector<Face>& faces, const Vector<uint32_t>& own,
                  Vector<uint32_t>& made) {
        const double scale = piece.scale, share = (1.0 - scale) / static_cast<double>(own.size());
        for (uint32_t p : own) {
            made[p] = weights_.rows();
            for (uint32_t q : own) {
                const double w = share + (p == q ? scale : 0.0);
                if (w != 0.0 && !weights_.entries.push_back(Entry{q, w}))
                    return false;
            }
            if (!weights_.end_row())
                return false;
        }
        for (Face f : faces) {
            Point normal;
            cross_of(corners_[f.points[0]], corners_[f.points[1]], corners_[f.points[2]], normal.at);
            for (double& c : normal.at)
                c *= turn_of(f);
            make_unit(normal);
            for (int k = 0; k < 3; ++k) {
                f.points[k] = made[f.points[k]];
                f.normals[k] = static_cast<uint32_t>(normals_.size());
            }
            if (!normals_.push_back(normal) || !out_faces_.push_back(f))
                return false;
        }
        return true;
    }

    // Each vertex as the sum of the piece's corners whose weights are the least, sum to 1 and give its place: an even
    // share each, and what the corners' spread about their middle makes of the vertex's way from it.
    bool add_other(const sl_ninja_smooth_piece& piece, const Vector<Face>& faces, const Vector<uint32_t>& own,
                   const Point& middle) {
        double inverse[3][3];
        if (!spread_of(own, middle, inverse))
            return refuse();
        const auto first = weights_.rows(), first_normal = static_cast<uint32_t>(normals_.size());
        for (uint32_t i = 0; i < piece.vertex_count; ++i) {
            double way[3] = {}, by[3] = {};
            Point normal;
            for (int c = 0; c < 3; ++c) {
                way[c] = piece.positions[3 * i + static_cast<uint32_t>(c)] - middle.at[c];
                normal.at[c] = piece.normals[3 * i + static_cast<uint32_t>(c)];
            }
            for (int r = 0; r < 3; ++r)
                for (int c = 0; c < 3; ++c)
                    by[r] += inverse[r][c] * way[c];
            for (uint32_t p : own) {
                double w = 1.0 / static_cast<double>(own.size());
                for (int c = 0; c < 3; ++c)
                    w += by[c] * (corners_[p].at[c] - middle.at[c]);
                if (!weights_.entries.push_back(Entry{p, w}))
                    return false;
            }
            make_unit(normal);
            if (!weights_.end_row() || !normals_.push_back(normal))
                return false;
        }
        const bool turned = turn_of(faces[0]) < 0.0;
        for (uint32_t i = 0; i < piece.index_count; i += 3) {
            Face f = faces[0];
            for (int k = 0; k < 3; ++k) {
                const uint32_t v = piece.indices[i + static_cast<uint32_t>(turned ? 2 - k : k)];
                f.points[k] = first + v;
                f.normals[k] = first_normal + v;
                f.uv[k][0] = piece.texcoords[2 * v];
                f.uv[k][1] = piece.texcoords[2 * v + 1];
                std::memcpy(f.colour[k], faces[0].colour[0], sizeof f.colour[k]);
            }
            if (!out_faces_.push_back(f))
                return false;
        }
        return true;
    }

    // The original vertex's parts as sums of its writes (vertex_parts), into recipes_ and recipe_shares_; none where
    // they are not its parts, which then do not move.
    bool recipes_of(uint32_t vertex) {
        if (still_.empty() && !still_.resize(m_.terms.size() + 1, uint8_t{0}))
            return false;
        const Vertex& v = m_.vertices[vertex];
        for (const bool normal : {true, false}) {
            bool inexact = false;
            if (!vertex_parts(m_, v, normal, false, still_.data(), still_.data(), chain_, recipes_, recipe_shares_,
                              inexact))
                return false;
            bool paired = recipes_.size() == v.part_count;
            for (uint32_t k = 0; paired && k < v.part_count; ++k)
                paired = recipes_[k].joint == m_.parts[v.first_part + k].joint;
            if (paired)
                return true;
        }
        recipes_.clear();
        return true;
    }

    // The writes' shares of the part of point on joint, each corner's scaled by scale; the part's end.
    bool add_shares(uint32_t point, uint32_t joint, double by) {
        const auto start = static_cast<uint32_t>(shares_.size());
        for (uint32_t i = weights_.starts[point]; i < weights_.starts[point + 1]; ++i) {
            const Entry& e = weights_.entries[i];
            const uint32_t vertex = source_[e.column];
            const Vertex& v = m_.vertices[vertex];
            if (!recipes_of(vertex))
                return false;
            const double scale = scale_of(v);
            for (uint32_t k = 0; k < recipes_.size(); ++k) {
                if (recipes_[k].joint != joint)
                    continue;
                const double w = e.weight * scale * m_.parts[v.first_part + k].weight * by;
                for (uint32_t x = 0; x < recipes_[k].count; ++x) {
                    const Share& share = recipe_shares_[recipes_[k].first + x];
                    uint32_t& at = share_at_[share.term];
                    if (at == none) {
                        at = static_cast<uint32_t>(shares_.size());
                        if (!shares_.push_back(Share{share.term, 0.0f}))
                            return false;
                    }
                    shares_[at].coefficient += static_cast<float>(w * share.coefficient);
                }
            }
        }
        for (uint32_t i = start; i < shares_.size(); ++i)
            share_at_[shares_[i].term] = none;
        return end_shares();
    }
    bool end_shares() { return share_starts_.push_back(static_cast<uint32_t>(shares_.size())); }

    // Point's parts, its strongest joints' alone, into parts, and their shares; its normal, facing, in each joint's
    // space where normal is set.
    bool point_parts(uint32_t point, uint32_t facing, bool normal, Vector<Part>& parts) {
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
                    rotate(inverse, normals_[facing].at, n);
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
            if (!parts.push_back(part) || !add_shares(point, j.joint, 1.0 / total / held))
                return false;
            if (held != w) {
                part.weight = static_cast<float>(w - held);
                part.position[0] = part.position[1] = part.position[2] = 0.0f;
                if (!parts.push_back(part) || !end_shares())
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

    // Section at's coat of fur, a section of its own after the others: its faces again in each layer, further out along
    // the hair, a vertex's alpha its layer's height, or 1 where nothing grows.
    bool add_coat(uint32_t at, Vector<Vertex>& vertices, Vector<Part>& parts, Vector<uint32_t>& indices,
                  Vector<uint32_t>& maps, Vector<uint32_t>& local, Vector<Section>& sections, Vector<Coat>& coats,
                  uint32_t& termed) {
        const sl_ninja_smooth_fur& fur = *o_.fur;
        const Section& from = m_.sections[at];
        if (!rounds(from) || (from.path != Path::textured && from.path != Path::color_textured))
            return true;
        Section s = from;
        s.first_strip = static_cast<uint32_t>(m_.strips.size());
        s.first_vertex = static_cast<uint32_t>(vertices.size());
        s.first_index = static_cast<uint32_t>(indices.size());
        s.first_joint = static_cast<uint32_t>(maps.size());
        s.strip_count = s.vertex_count = s.index_count = 0;
        const bool normal = needs_normal(from.path, from.bits);
        for (uint32_t layer = 1; layer <= fur.layers; ++layer) {
            const double t = double{static_cast<float>(layer)} / fur.layers, lean = std::pow(t, 1.4);
            HashMap<OutKey, uint32_t> made;
            for (size_t n = 0; n < furred_faces_; ++n) {
                const Face& f = out_faces_[n];
                if (f.section != at ||
                    (hairs_[f.points[0]].share < least_share && hairs_[f.points[1]].share < least_share &&
                     hairs_[f.points[2]].share < least_share))
                    continue;
                for (int k = 0; k < 3; ++k) {
                    const Hair& hair = hairs_[f.points[k]];
                    Vertex v;
                    for (int c = 0; c < 3; ++c)
                        v.colour[c] = static_cast<uint8_t>(f.colour[k][c] + 0.5f);
                    // Towards a bare corner the hairs thin out.
                    const double height = std::min(t + std::max(1.0 - hair.share / thin_share, 0.0), 1.0);
                    v.colour[3] = static_cast<uint8_t>(height * 255.0 + 0.5);
                    std::memcpy(v.uv, f.uv[k], sizeof v.uv);
                    uint32_t colour;
                    std::memcpy(&colour, v.colour, sizeof colour);
                    const auto found = made.try_emplace(
                        OutKey{f.points[k], f.normals[k], colour, float_word(v.uv[0]), float_word(v.uv[1])},
                        s.vertex_count);
                    if (!found.value)
                        return false;
                    if (found.inserted) {
                        v.value = value_of(f.points[k]);
                        v.first_part = static_cast<uint32_t>(parts.size());
                        if (!point_parts(f.points[k], f.normals[k], normal, parts))
                            return false;
                        v.part_count = static_cast<uint32_t>(parts.size()) - v.first_part;
                        double by[3];
                        for (int c = 0; c < 3; ++c)
                            by[c] = double{fur.length} * hair.share *
                                    (hair_stand * t * hair.out.at[c] + lean * hair.lay.at[c]);
                        for (uint32_t p = v.first_part; p < parts.size(); ++p) {
                            sl_mat34 inverse;
                            double own[3] = {};
                            if (invert(rest_[parts[p].joint], inverse))
                                rotate(inverse, by, own);
                            for (int c = 0; c < 3; ++c)
                                parts[p].position[c] += static_cast<float>(own[c]);
                            if (local[parts[p].joint] == none) {
                                local[parts[p].joint] = 0;
                                if (!maps.push_back(parts[p].joint))
                                    return false;
                            }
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
        }
        s.joint_count = static_cast<uint32_t>(maps.size()) - s.first_joint;
        for (uint32_t i = s.first_joint; i < maps.size(); ++i)
            local[maps[i]] = none;
        if (s.joint_count > section_joint_limit)
            too_many_joints_ = true;
        return s.index_count == 0 || (sections.push_back(s) && coats.push_back(Coat{at, fur.tile}));
    }

    bool write() {
        Vector<Vertex> vertices;
        Vector<Part> parts;
        Vector<uint32_t> indices, maps, local;
        Vector<Section> sections;
        if (!sections.assign(m_.sections.data(), m_.sections.size()) || !local.resize(m_.nodes.size(), none))
            return false;
        if (!share_starts_.push_back(0u) || !share_at_.resize(m_.terms.size(), none))
            return false;
        uint32_t termed = 0;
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
                    if (v.part_count != 0 && !recipes_of(from.first_vertex + i))
                        return false;
                    for (uint32_t k = 0; k < v.part_count; ++k) {
                        if (!parts.push_back(m_.parts[first + k]))
                            return false;
                        for (uint32_t x = 0; k < recipes_.size() && x < recipes_[k].count; ++x)
                            if (!shares_.push_back(recipe_shares_[recipes_[k].first + x]))
                                return false;
                        if (!end_shares())
                            return false;
                    }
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
            for (const Face& f : out_faces_) {
                if (f.section != at)
                    continue;
                for (int k = 0; k < 3; ++k) {
                    Vertex v;
                    for (int c = 0; c < 4; ++c)
                        v.colour[c] = static_cast<uint8_t>(f.colour[k][c] + 0.5f);
                    std::memcpy(v.uv, f.uv[k], sizeof v.uv);
                    uint32_t colour;
                    std::memcpy(&colour, v.colour, sizeof colour);
                    const auto found = made.try_emplace(
                        OutKey{f.points[k], f.normals[k], colour, float_word(v.uv[0]), float_word(v.uv[1])},
                        s.vertex_count);
                    if (!found.value)
                        return false;
                    if (found.inserted) {
                        v.value = value_of(f.points[k]);
                        v.first_part = static_cast<uint32_t>(parts.size());
                        if (!point_parts(f.points[k], f.normals[k], normal, parts))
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
        Vector<Coat> coats;
        for (uint32_t at = 0; o_.fur && !too_many_joints_ && at < m_.sections.size(); ++at)
            if (!add_coat(at, vertices, parts, indices, maps, local, sections, coats, termed))
                return false;
        if (too_many_joints_)
            return true;
        m_.sections.swap(sections);
        m_.coats.swap(coats);
        m_.vertices.swap(vertices);
        m_.parts.swap(parts);
        m_.indices.swap(indices);
        m_.joint_maps.swap(maps);
        m_.share_starts.swap(share_starts_);
        m_.shares.swap(shares_);
        m_.counts.sections = static_cast<uint32_t>(m_.sections.size());
        m_.counts.vertices = static_cast<uint32_t>(m_.vertices.size());
        m_.counts.triangles = static_cast<uint32_t>(m_.indices.size() / 3);
        m_.counts.term_vertices = termed;
        m_.flags |= smoothed_flag;
        uint64_t key = hash_combine(m_.key, 0x534D4F4F5448u); // "SMOOTH"
        for (uint32_t v :
             {o_.steps, o_.cage_passes, float_word(o_.cage_amount), o_.max_joints, float_word(o_.sharp_angle),
              o_.sharp_faces, o_.smooth_texcoords, o_.crisp_edge_count, o_.piece_count, o_.move_count})
            key = hash_combine(key, v);
        for (uint32_t i = 0; i < o_.lining_count; ++i) {
            key = hash_combine(hash_combine(key, o_.linings[i].corner), float_word(o_.linings[i].depth));
            for (float c : o_.linings[i].facing)
                key = hash_combine(key, float_word(c));
        }
        if (const sl_ninja_smooth_fur* fur = o_.fur) {
            key = hash_combine(hash_combine(key, float_word(fur->length)), fur->layers);
            for (float c : {fur->tile, fur->lay[0], fur->lay[1], fur->lay[2]})
                key = hash_combine(key, float_word(c));
            for (uint32_t i = 0; i < fur->hair_count; ++i)
                key = hash_combine(hash_combine(key, fur->hairs[i].corner), float_word(fur->hairs[i].share));
        }
        for (uint32_t i = 0; i < o_.move_count; ++i) {
            key = hash_combine(key, o_.moves[i].corner);
            for (float c : o_.moves[i].by)
                key = hash_combine(key, float_word(c));
        }
        for (uint32_t i = 0; i < o_.skin_count; ++i) {
            key = hash_combine(hash_combine(key, 0x534B494Eu), o_.skins[i].corner); // "SKIN"
            for (float c : o_.skins[i].by)
                key = hash_combine(key, float_word(c));
        }
        for (uint32_t i = 0; i < o_.light_count; ++i) {
            key = hash_combine(hash_combine(key, 0x4C495445u), o_.lights[i].corner); // "LITE"
            for (float c : o_.lights[i].towards)
                key = hash_combine(key, float_word(c));
        }
        for (uint32_t i = 0; i < o_.blunt_count; ++i)
            key = hash_combine(hash_combine(key, 0x424C4E54u), o_.blunts[i]); // "BLNT"
        for (uint32_t i = 0; i < 2 * o_.crisp_edge_count; ++i)
            key = hash_combine(key, o_.crisp_edges[i]);
        for (uint32_t i = 0; i < o_.piece_count; ++i) {
            const sl_ninja_smooth_piece& p = o_.pieces[i];
            key = hash_combine(hash_combine(key, p.corner), float_word(p.scale));
            if (!p.positions)
                continue;
            for (uint32_t k = 0; k < 3 * p.vertex_count; ++k)
                key = hash_combine(hash_combine(key, float_word(p.positions[k])), float_word(p.normals[k]));
            for (uint32_t k = 0; k < 2 * p.vertex_count; ++k)
                key = hash_combine(key, float_word(p.texcoords[k]));
            for (uint32_t k = 0; k < p.index_count; ++k)
                key = hash_combine(key, p.indices[k]);
        }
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
    Vector<uint32_t> light_of_;      // per corner: the option that lights its faces, or none
    Vector<uint32_t> source_;        // per corner: the vertex it moves as
    Vector<Face> faces_, out_faces_; // faces_: those rounded, once find_pieces took the others out
    Vector<uint32_t> up_;            // per corner: towards the root of its connected piece
    Vector<double> agree_;           // per root: below 0 where the piece is wound against its normals
    Vector<uint32_t> piece_of_;      // per root: the option's piece, or none
    Vector<Vector<Face>> piece_faces_;
    bool invalid_ = false;
    Sharp sharp_;
    Matrix weights_;
    Vector<Point> normals_;
    Vector<JointSum> sums_;
    Vector<Hair> hairs_;      // per new point of the surface, with fur
    size_t furred_faces_ = 0; // of the new faces, the first ones
    Vector<Share> shares_;    // per new part, by share_starts_
    Vector<uint32_t> share_starts_;
    Vector<uint32_t> share_at_; // per write: its share in the part being made, or none
    Vector<uint32_t> chain_;
    Vector<Recipe> recipes_; // of the vertex recipes_of was asked for last
    Vector<Share> recipe_shares_;
    Vector<uint8_t> still_; // no write moved or turned, for vertex_parts
};

} // namespace

bool smooth_corners(sl_ninja_model& model, Vector<float>& corners, Vector<uint32_t>& triangles) {
    sl_ninja_smooth options{};
    options.steps = 1;
    return Rounder(model, options).corners(corners, triangles);
}

Smoothed smooth_model(sl_ninja_model& model, const sl_ninja_smooth& options) {
    const Smoothed result = Rounder(model, options).run();
    return result == Smoothed::done && !(model.flags & smoothed_flag) ? Smoothed::left : result;
}

} // namespace sonar::ninja
