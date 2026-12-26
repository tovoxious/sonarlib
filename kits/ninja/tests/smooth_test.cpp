// SPDX-License-Identifier: GPL-3.0-or-later
// kits/ninja's rounding off (sl_ninja_compile_chunk_smooth): made-up shapes, each compiled as it is and rounded, and
// the rounded one's points taken from its parts, in the rest pose and bent.
#include <sonar/kit/ninja/ninja.h>

#include "chunk_lists.hpp"
#include "compile.hpp"
#include "frames.hpp"
#include "sl_test.hpp"

#include <cmath>
#include <cstdint>
#include <set>
#include <vector>

using namespace sonar::ninja;
using namespace ninja_test;

namespace {

sl_ninja_smooth options(uint32_t steps, uint32_t passes = 4) {
    sl_ninja_smooth o{};
    o.struct_size = sizeof o;
    o.steps = steps;
    o.cage_passes = passes;
    o.cage_amount = 0.7f;
    o.max_joints = 12;
    return o;
}

struct Model {
    sl_ninja_model* m = nullptr;
    sl_result result = SL_OK;
    Model(Built& b, uint32_t root, uint32_t flags, const sl_ninja_smooth* smooth) {
        result = smooth ? sl_ninja_compile_chunk_smooth(b.src(), root, flags, smooth, &m)
                        : sl_ninja_compile_chunk(b.src(), root, flags, &m);
        REQUIRE_EQ(result, SL_OK);
    }
    Model(const Model&) = delete;
    Model& operator=(const Model&) = delete;
    ~Model() { sl_ninja_model_release(m); }
    uint32_t triangles() const { return m->counts.triangles; }
};

float distance(const P& a, const P& b) { return std::hypot(a.x - b.x, a.y - b.y, a.z - b.z); }

// Every vertex's point, or its normal, from its parts, under the rest pose or nodes'.
std::vector<P> posed(const sl_ninja_model* m, const sl_ninja_node* nodes = nullptr, bool normals = false) {
    std::vector<sl_mat34> at(m->nodes.size());
    REQUIRE_EQ(sl_ninja_pose(m, nodes, nullptr, at.data(), static_cast<uint32_t>(at.size())), at.size());
    std::vector<P> out;
    for (const Vertex& v : m->vertices) {
        float sum[3] = {};
        for (uint32_t k = 0; k < v.part_count; ++k) {
            const Part& part = m->parts[v.first_part + k];
            REQUIRE(part.joint < at.size());
            const float* q = normals ? part.normal : part.position;
            for (int r = 0; r < 3; ++r) {
                const float* row = at[part.joint].m[r];
                sum[r] += part.weight * (row[0] * q[0] + row[1] * q[1] + row[2] * q[2] + (normals ? 0.0f : row[3]));
            }
        }
        out.push_back({sum[0], sum[1], sum[2]});
    }
    return out;
}

// The faces of a box whose corner n is x = n & 1, y = n & 2, z = n & 4, each a strip that turns the same way.
void box_strips(Image& im) {
    strips(im, 0x40, 0, {{4, 5, 6, 7}, {0, 2, 1, 3}, {1, 3, 5, 7}, {0, 4, 2, 6}, {2, 6, 3, 7}, {0, 1, 4, 5}});
}

uint32_t cube(Image& im) {
    const uint32_t m = model(im);
    const uint32_t v = im.at();
    for (uint32_t n = 0; n < 8; ++n) {
        const float x = n & 1 ? 1.0f : -1.0f, y = n & 2 ? 1.0f : -1.0f, z = n & 4 ? 1.0f : -1.0f, k = 0.57735f;
        vertices_29(im, n, {{x, y, z}}, {x * k, y * k, z * k});
    }
    vertices_end(im);
    const uint32_t p = im.at();
    box_strips(im);
    polygons_end(im);
    set_lists(im, m, v, p);
    return m;
}

// An open square tube along x of four rings, on two nodes: the second, at x = 2, has the third ring's half and the
// fourth's all.
struct Tube {
    uint32_t root, second;
};
const P ring[4] = {{0, 1, 1}, {0, 1, -1}, {0, -1, -1}, {0, -1, 1}};
void tube_strips(Image& im) {
    std::vector<std::vector<int16_t>> runs;
    for (int16_t r = 0; r < 3; ++r) {
        std::vector<int16_t> run;
        for (int16_t k = 0; k <= 4; ++k) {
            run.push_back(static_cast<int16_t>(r * 4 + k % 4));
            run.push_back(static_cast<int16_t>(r * 4 + 4 + k % 4));
        }
        runs.push_back(run);
    }
    strips(im, 0x40, 0, {runs[0], runs[1], runs[2]});
}
Tube tube(Image& im, float wide = 1.0f) {
    const uint32_t a = object(im, 0), b = object(im, 0, 2, 0, 0);
    set_child(im, a, b);
    const uint32_t ma = model(im), mb = model(im);
    set_model(im, a, ma);
    set_model(im, b, mb);
    const uint32_t va = im.at();
    for (uint32_t r = 0; r < 2; ++r)
        for (uint32_t k = 0; k < 4; ++k)
            vertices_29(im, r * 4 + k, {{static_cast<float>(r), wide * ring[k].y, wide * ring[k].z}}, ring[k]);
    for (uint16_t k = 0; k < 4; ++k)
        vertices_2c(im, 0, 8, {{{2, wide * ring[k].y, wide * ring[k].z}, 128, k}}, ring[k]);
    vertices_end(im);
    const uint32_t vb = im.at();
    for (uint16_t k = 0; k < 4; ++k)
        vertices_2c(im, 1, 8, {{{0, wide * ring[k].y, wide * ring[k].z}, 128, k}}, ring[k]);
    for (uint32_t k = 0; k < 4; ++k)
        vertices_29(im, 12 + k, {{1, wide * ring[k].y, wide * ring[k].z}}, ring[k]);
    vertices_end(im);
    const uint32_t p = im.at();
    tube_strips(im);
    polygons_end(im);
    set_lists(im, ma, va, 0);
    set_lists(im, mb, vb, p);
    return {a, b};
}

std::vector<sl_ninja_node> bent(const sl_ninja_model* m) {
    std::vector<sl_ninja_node> nodes;
    for (const sl_ninja_model_node& n : m->nodes)
        nodes.push_back(n.node);
    nodes[0].angles[1] = 0x1200;
    nodes[1].angles[2] = 0x2A00;
    return nodes;
}

} // namespace

TEST_CASE("kit ninja smooth: each step makes four triangles of one, and the key says which") {
    Built b;
    const uint32_t m = cube(b.image);
    const sl_ninja_smooth one = options(1), two = options(2);
    const Model plain(b, m, SL_NINJA_COMPILE_MODEL, nullptr), a(b, m, SL_NINJA_COMPILE_MODEL, &one),
        c(b, m, SL_NINJA_COMPILE_MODEL, &two);
    CHECK_EQ(plain.triangles(), 12u);
    CHECK_EQ(a.triangles(), 4 * 12u);
    CHECK_EQ(c.triangles(), 16 * 12u);
    CHECK_EQ(c.m->counts.vertices, c.m->vertices.size());
    CHECK(a.m->key != plain.m->key);
    CHECK(a.m->key != c.m->key);
    sl_ninja_smooth other = two;
    other.cage_amount = 0.5f;
    CHECK(Model(b, m, SL_NINJA_COMPILE_MODEL, &other).m->key != c.m->key);
    other = two;
    other.max_joints = 4;
    CHECK(Model(b, m, SL_NINJA_COMPILE_MODEL, &other).m->key != c.m->key);
    // A closed cube welds into one surface: V - E + F = 2, with F triangles and 3F / 2 edges.
    CHECK_EQ(c.m->vertices.size(), size_t{2 + 16 * 12 / 2});
}

TEST_CASE("kit ninja smooth: a rounded box keeps its size and its normals point out") {
    Built b;
    const uint32_t m = cube(b.image);
    const sl_ninja_smooth two = options(2), bare = options(2, 0);
    const Model kept(b, m, SL_NINJA_COMPILE_MODEL, &two), shrunk(b, m, SL_NINJA_COMPILE_MODEL, &bare);
    const auto points = posed(kept.m), normals = posed(kept.m, nullptr, true), small = posed(shrunk.m);
    float most = 0.0f, most_small = 0.0f;
    for (size_t i = 0; i < points.size(); ++i) {
        most = std::fmax(most, points[i].x);
        most_small = std::fmax(most_small, small[i].x);
        CHECK(std::fabs(std::hypot(normals[i].x, normals[i].y, normals[i].z) - 1.0f) < 1e-4f);
        CHECK(points[i].x * normals[i].x + points[i].y * normals[i].y + points[i].z * normals[i].z > 0.0f);
    }
    CHECK(most_small < 0.9f);
    CHECK(most > 0.95f);
    CHECK(most < 1.6f);
}

TEST_CASE("kit ninja smooth: corners under the sharp angle keep their place, and their faces when asked") {
    Built b;
    const uint32_t m = cube(b.image); // 270 degrees of surface around each corner
    const sl_ninja_smooth two = options(2);
    sl_ninja_smooth blunt = two, tips = two, crisp = two;
    blunt.sharp_angle = 200.0f;
    tips.sharp_angle = crisp.sharp_angle = 280.0f;
    crisp.sharp_faces = 1;
    const Model round(b, m, SL_NINJA_COMPILE_MODEL, &two), same(b, m, SL_NINJA_COMPILE_MODEL, &blunt),
        pinned(b, m, SL_NINJA_COMPILE_MODEL, &tips), box(b, m, SL_NINJA_COMPILE_MODEL, &crisp);
    const auto r = posed(round.m), s = posed(same.m), p = posed(pinned.m), x = posed(box.m);
    REQUIRE_EQ(r.size(), s.size());
    for (size_t i = 0; i < r.size(); ++i)
        CHECK(distance(r[i], s[i]) < 1e-6f);
    const auto corners = [](const std::vector<P>& points) {
        uint32_t n = 0;
        for (const P& q : points)
            n += distance({std::fabs(q.x), std::fabs(q.y), std::fabs(q.z)}, {1, 1, 1}) < 1e-5f ? 1u : 0u;
        return n;
    };
    CHECK_EQ(corners(r), 0u);
    CHECK_EQ(corners(p), 8u);
    CHECK_EQ(corners(x), 8u);
    // Every face of the box meets such a corner, so it stays a box; without them its faces bend.
    float off_box = 0.0f, off_pinned = 0.0f;
    const auto off = [](const P& q) {
        return std::fabs(std::fmax(std::fabs(q.x), std::fmax(std::fabs(q.y), std::fabs(q.z))) - 1.0f);
    };
    for (size_t i = 0; i < x.size(); ++i) {
        off_box = std::fmax(off_box, off(x[i]));
        off_pinned = std::fmax(off_pinned, off(p[i]));
    }
    CHECK(off_box < 1e-5f);
    CHECK(off_pinned > 0.05f);
    CHECK(same.m->key != round.m->key);
    CHECK(box.m->key != pinned.m->key);
    // An open edge's corner has little surface around it and is no spike: the tube's stay round.
    const Tube t = tube(b.image);
    sl_ninja_smooth low = two;
    low.sharp_angle = 300.0f;
    const auto plain = posed(Model(b, t.root, 0, &two).m), open = posed(Model(b, t.root, 0, &low).m);
    REQUIRE_EQ(plain.size(), open.size());
    for (size_t i = 0; i < plain.size(); ++i)
        CHECK(distance(plain[i], open[i]) < 1e-6f);
}

TEST_CASE("kit ninja smooth: a blunt corner rounds off as if it were not under the sharp angle") {
    Built b;
    const uint32_t m = cube(b.image);
    sl_ninja_smooth o = options(2);
    const Model round(b, m, SL_NINJA_COMPILE_MODEL, &o);
    o.sharp_angle = 300.0f; // more than the 270 of a cube's corner
    o.sharp_faces = 1;
    const Model sharp(b, m, SL_NINJA_COMPILE_MODEL, &o);
    uint32_t all[8] = {0, 1, 2, 3, 4, 5, 6, 7};
    o.blunts = all;
    o.blunt_count = 8;
    const Model blunt(b, m, SL_NINJA_COMPILE_MODEL, &o);
    CHECK(blunt.m->key != sharp.m->key);
    const auto is = posed(blunt.m), want = posed(round.m), kept = posed(sharp.m);
    REQUIRE(is.size() == want.size());
    float most = 0.0f, moved = 0.0f;
    for (size_t i = 0; i < is.size(); ++i) {
        most = std::max(most, distance(is[i], want[i]));
        moved = std::max(moved, distance(kept[i], want[i]));
    }
    CHECK(most < 1e-5f);
    CHECK(moved > 0.05f);
    all[7] = 8; // one it does not have
    sl_ninja_model* made = nullptr;
    CHECK_EQ(sl_ninja_compile_chunk_smooth(b.src(), m, SL_NINJA_COMPILE_MODEL, &o, &made), SL_ERROR_INVALID_ARGUMENT);
}

TEST_CASE("kit ninja smooth: rounding and bending come to the same in either order") {
    Built b;
    const Tube t = tube(b.image);
    const sl_ninja_smooth two = options(2);
    for (const uint32_t flags : {0u, SL_NINJA_COMPILE_MOTION, SL_NINJA_COMPILE_ALL_NODES}) {
        const Model plain(b, t.root, flags, nullptr), round(b, t.root, flags, &two);
        REQUIRE_EQ(plain.m->vertices.size(), size_t{16});
        CHECK_EQ(round.triangles(), 16 * 24u);
        const auto nodes = bent(plain.m);
        // The bent tube as a model of its own, each corner a plain point, rounded after the bend.
        const auto corners = posed(plain.m, nodes.data());
        std::vector<P> slots(16);
        for (size_t i = 0; i < corners.size(); ++i)
            slots[plain.m->values[plain.m->vertices[i].value].slot] = corners[i];
        Built c;
        const uint32_t stiff = model(c.image), v = c.image.at();
        for (uint32_t i = 0; i < 16; ++i)
            vertices_29(c.image, i, {slots[i]}, ring[i % 4]);
        vertices_end(c.image);
        const uint32_t p = c.image.at();
        tube_strips(c.image);
        polygons_end(c.image);
        set_lists(c.image, stiff, v, p);
        const Model after(c, stiff, SL_NINJA_COMPILE_MODEL, &two);
        const auto x = posed(round.m, nodes.data()), y = posed(after.m);
        REQUIRE_EQ(x.size(), y.size());
        float worst = 0.0f;
        for (size_t i = 0; i < x.size(); ++i)
            worst = std::fmax(worst, distance(x[i], y[i]));
        CHECK(worst < 1e-3f);
    }
}

TEST_CASE("kit ninja smooth: weights sum to 1, over no more joints than asked") {
    Built b;
    const Tube t = tube(b.image);
    for (const uint32_t limit : {12u, 1u}) {
        sl_ninja_smooth o = options(2);
        o.max_joints = limit;
        const Model round(b, t.root, 0, &o);
        uint32_t most = 0;
        for (const Vertex& v : round.m->vertices) {
            float sum = 0.0f;
            std::set<uint32_t> joints;
            for (uint32_t k = 0; k < v.part_count; ++k) {
                sum += round.m->parts[v.first_part + k].weight;
                joints.insert(round.m->parts[v.first_part + k].joint);
            }
            CHECK(std::fabs(sum - 1.0f) < 1e-5f);
            most = std::max(most, static_cast<uint32_t>(joints.size()));
        }
        CHECK_EQ(most, limit == 1 ? 1u : 2u);
    }
}

TEST_CASE("kit ninja smooth: open edges stay where they are and nothing blows up") {
    const auto lone = [](Image& im, std::initializer_list<P> points, std::vector<int16_t> run) {
        const uint32_t m = model(im), v = im.at();
        vertices_29(im, 0, points, {0, 0, 1});
        vertices_end(im);
        const uint32_t p = im.at();
        strips(im, 0x40, 0, {run});
        polygons_end(im);
        set_lists(im, m, v, p);
        return m;
    };
    Built one, strip;
    const uint32_t a = lone(one.image, {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}}, {0, 1, 2});
    const uint32_t s =
        lone(strip.image, {{0, 0, 0}, {0, 1, 0}, {1, 0, 0}, {1, 1, 0}, {2, 0, 0}, {2, 1, 0}}, {0, 1, 2, 3, 4, 5});
    const sl_ninja_smooth two = options(2);
    for (Built* b : {&one, &strip}) {
        const uint32_t m = b == &one ? a : s;
        const Model plain(*b, m, SL_NINJA_COMPILE_MODEL, nullptr), round(*b, m, SL_NINJA_COMPILE_MODEL, &two);
        CHECK_EQ(round.triangles(), 16 * plain.triangles());
        const auto points = posed(round.m);
        for (const P& p : points)
            CHECK((std::isfinite(p.x) && std::isfinite(p.y) && std::fabs(p.z) < 1e-6f));
        for (const P& corner : posed(plain.m)) {
            float nearest = 1e9f;
            for (const P& p : points)
                nearest = std::fmin(nearest, distance(p, corner));
            CHECK(nearest < 0.1f);
        }
    }
}

TEST_CASE("kit ninja smooth: a mirrored part's normals point out too") {
    Built b;
    Image& im = b.image;
    const uint32_t o = object(im, 0), m = cube(im);
    set_model(im, o, m);
    im.set32(o + 0x20, bits(-1.0f)); // x mirrored
    const sl_ninja_smooth two = options(2);
    const Model round(b, o, 0, &two);
    CHECK_EQ(round.triangles(), 16 * 12u);
    const auto points = posed(round.m), normals = posed(round.m, nullptr, true);
    for (size_t i = 0; i < points.size(); ++i)
        CHECK(points[i].x * normals[i].x + points[i].y * normals[i].y + points[i].z * normals[i].z > 0.0f);
}

TEST_CASE("kit ninja smooth: two textures meet without a gap, their coordinates split in the middle") {
    Built b;
    Image& im = b.image;
    const uint32_t m = model(im), v = im.at();
    vertices_29(im, 0, {{0, 0, 0}, {0, 1, 0}, {1, 0, 1}, {1, 1, 1}, {2, 0, 0}, {2, 1, 0}}, {0, 0, 1});
    vertices_end(im);
    const uint32_t p = im.at();
    im.u16(8), im.u16(1); // texture 1
    strips(im, 0x41, 0, {{0, 0, 0, 1, 0, 256, 2, 256, 0, 3, 256, 256}}, 3);
    im.u16(8), im.u16(2); // texture 2
    strips(im, 0x41, 0, {{2, 0, 0, 3, 0, 256, 4, 256, 0, 5, 256, 256}}, 3);
    polygons_end(im);
    set_lists(im, m, v, p);
    const sl_ninja_smooth one = options(1);
    const Model round(b, m, SL_NINJA_COMPILE_MODEL, &one);
    REQUIRE_EQ(round.m->sections.size(), size_t{2});
    const auto points = posed(round.m);
    uint32_t shared = 0;
    for (uint32_t i = 0; i < round.m->sections[0].vertex_count; ++i)
        for (uint32_t k = 0; k < round.m->sections[1].vertex_count; ++k)
            shared += distance(points[i], points[round.m->sections[1].first_vertex + k]) < 1e-6f ? 1u : 0u;
    CHECK_EQ(shared, 3u); // the seam's two corners and its middle
    CHECK_EQ(round.m->sections[0].texture, 1);
    CHECK_EQ(round.m->sections[1].texture, 2);
    std::set<float> s;
    for (const Vertex& vertex : round.m->vertices)
        s.insert(vertex.uv[0]);
    CHECK((s == std::set<float>{0.0f, 0.5f, 1.0f}));
}

TEST_CASE("kit ninja smooth: a rounded model is written and read, and what cannot use it refuses it") {
    Built b;
    const Tube t = tube(b.image);
    const sl_ninja_smooth two = options(2);
    const Model round(b, t.root, SL_NINJA_COMPILE_MOTION, &two);
    std::vector<uint8_t> bytes(sl_ninja_model_write(round.m, nullptr, 0));
    REQUIRE_EQ(sl_ninja_model_write(round.m, bytes.data(), bytes.size()), bytes.size());
    sl_ninja_model* back = nullptr;
    REQUIRE_EQ(sl_ninja_model_read(bytes.data(), bytes.size(), &back), SL_OK);
    CHECK_EQ(sl_ninja_model_key(back), sl_ninja_model_key(round.m));
    CHECK_EQ(back->counts.triangles, 16 * 24u);
    std::vector<sl_mat34> at(2);
    REQUIRE_EQ(sl_ninja_pose(back, nullptr, nullptr, at.data(), 2), 2u);
    sl_ninja_skin_check check{};
    check.struct_size = sizeof check;
    REQUIRE_EQ(sl_ninja_model_check_skin(back, at.data(), 2, nullptr, 1e-4f, &check), SL_OK);
    CHECK_EQ(check.vertices, 0u);
    CHECK_EQ(check.over, 0u);
    sl_ninja_model_release(back);
}

// Every edge of the cube, its faces' diagonals not among them, for corners numbered as cube's strips first reach them.
std::vector<uint32_t> box_edges(const sl_ninja_model* plain) {
    const auto points = posed(plain);
    std::vector<P> corners;
    for (const P& p : points) {
        bool seen = false;
        for (const P& c : corners)
            seen = seen || distance(c, p) < 1e-5f;
        if (!seen)
            corners.push_back(p);
    }
    std::vector<uint32_t> edges;
    for (uint32_t a = 0; a < corners.size(); ++a)
        for (uint32_t b = a + 1; b < corners.size(); ++b)
            if (std::fabs(distance(corners[a], corners[b]) - 2.0f) < 1e-5f) {
                edges.push_back(a);
                edges.push_back(b);
            }
    return edges;
}

TEST_CASE("kit ninja smooth: a cube of crisp edges keeps its corners, its flat sides and their shading") {
    Built b;
    const uint32_t m = cube(b.image);
    const Model plain(b, m, SL_NINJA_COMPILE_MODEL, nullptr);
    const std::vector<uint32_t> edges = box_edges(plain.m);
    REQUIRE_EQ(edges.size(), size_t{24});
    sl_ninja_smooth o = options(2);
    const Model round(b, m, SL_NINJA_COMPILE_MODEL, &o);
    o.crisp_edges = edges.data();
    o.crisp_edge_count = 12;
    const Model box(b, m, SL_NINJA_COMPILE_MODEL, &o);
    CHECK(box.m->key != round.m->key);
    CHECK_EQ(box.triangles(), 16 * 12u);
    const auto points = posed(box.m), normals = posed(box.m, nullptr, true);
    std::set<std::vector<int>> at, facing;
    for (size_t i = 0; i < points.size(); ++i) {
        const P& p = points[i];
        CHECK_NEAR(std::fmax(std::fabs(p.x), std::fmax(std::fabs(p.y), std::fabs(p.z))), 1.0f, 1e-5f);
        const P& n = normals[i];
        CHECK_NEAR(std::fmax(std::fabs(n.x), std::fmax(std::fabs(n.y), std::fabs(n.z))), 1.0f, 1e-4f);
        CHECK_NEAR(p.x * n.x + p.y * n.y + p.z * n.z, 1.0f, 1e-4f);
        facing.insert({static_cast<int>(std::lround(n.x)), static_cast<int>(std::lround(n.y)),
                       static_cast<int>(std::lround(n.z))});
        if (std::fabs(p.x) + std::fabs(p.y) + std::fabs(p.z) > 2.9999f)
            at.insert({static_cast<int>(std::lround(p.x)), static_cast<int>(std::lround(p.y)),
                       static_cast<int>(std::lround(p.z))});
    }
    CHECK_EQ(at.size(), size_t{8});
    CHECK_EQ(facing.size(), size_t{6});
}

TEST_CASE("kit ninja smooth: a moved corner takes its new place and the others keep theirs") {
    Built b;
    const uint32_t m = cube(b.image);
    const Model plain(b, m, SL_NINJA_COMPILE_MODEL, nullptr);
    const std::vector<uint32_t> edges = box_edges(plain.m);
    sl_ninja_smooth o = options(2);
    o.crisp_edges = edges.data();
    o.crisp_edge_count = 12;
    const Model box(b, m, SL_NINJA_COMPILE_MODEL, &o);
    sl_ninja_smooth_move moves[2] = {{0, {0.25f, -0.5f, 0.125f}}, {0, {0.0f, 0.0f, 0.0f}}};
    o.moves = moves;
    o.move_count = 1;
    const Model moved(b, m, SL_NINJA_COMPILE_MODEL, &o);
    CHECK(moved.m->key != box.m->key);
    const auto before = posed(box.m), after = posed(moved.m), corners = posed(plain.m);
    const auto holds = [](const std::vector<P>& points, const P& at) {
        for (const P& p : points)
            if (distance(p, at) < 1e-5f)
                return true;
        return false;
    };
    const P from = corners[0], to{from.x + 0.25f, from.y - 0.5f, from.z + 0.125f};
    CHECK(holds(before, from));
    CHECK(!holds(after, from));
    CHECK(holds(after, to));
    for (const P& p : corners)
        CHECK(distance(p, from) < 1e-5f || holds(after, p));
    sl_ninja_model* made = nullptr;
    o.move_count = 2; // the same corner twice
    CHECK_EQ(sl_ninja_compile_chunk_smooth(b.src(), m, SL_NINJA_COMPILE_MODEL, &o, &made), SL_ERROR_INVALID_ARGUMENT);
    moves[1].corner = 8; // one it does not have
    CHECK_EQ(sl_ninja_compile_chunk_smooth(b.src(), m, SL_NINJA_COMPILE_MODEL, &o, &made), SL_ERROR_INVALID_ARGUMENT);
}

// Two cubes on two nodes, the second at x = 5.
uint32_t two_cubes(Image& im) {
    const uint32_t a = object(im, 0), c = object(im, 0, 5, 0, 0);
    set_child(im, a, c);
    const uint32_t ma = cube(im), mc = cube(im);
    set_model(im, a, ma);
    set_model(im, c, mc);
    return a;
}
const float spike[4][3] = {{4.5f, 0, 0}, {5.5f, 0, 0}, {5, 0.5f, 0}, {5, 0, 0.75f}};
const uint32_t spike_faces[12] = {0, 2, 1, 0, 1, 3, 1, 2, 3, 2, 0, 3};

TEST_CASE("kit ninja smooth: a piece put in place of another leaves none of it and moves with its node") {
    Built b;
    const uint32_t root = two_cubes(b.image);
    const float coords[4][2] = {{0, 0}, {1, 0}, {0, 1}, {0.25f, 0.5f}};
    float out[4][3];
    for (int i = 0; i < 4; ++i)
        for (int c = 0; c < 3; ++c)
            out[i][c] = c == 2 ? 1.0f : 0.0f;
    sl_ninja_smooth o = options(2);
    const Model round(b, root, 0, &o);
    sl_ninja_smooth_piece piece{};
    piece.corner = 8; // the second cube's first
    piece.positions = spike[0];
    piece.normals = out[0];
    piece.texcoords = coords[0];
    piece.vertex_count = 4;
    piece.indices = spike_faces;
    piece.index_count = 12;
    o.pieces = &piece;
    o.piece_count = 1;
    const Model swapped(b, root, 0, &o);
    CHECK(swapped.m->key != round.m->key);
    CHECK_EQ(swapped.triangles(), 16 * 12u + 4u);
    const auto nodes = bent(swapped.m);
    const auto rest = posed(swapped.m), turned = posed(swapped.m, nodes.data());
    std::vector<sl_mat34> still(2), at(2);
    REQUIRE_EQ(sl_ninja_pose(swapped.m, nullptr, nullptr, still.data(), 2), 2u);
    REQUIRE_EQ(sl_ninja_pose(swapped.m, nodes.data(), nullptr, at.data(), 2), 2u);
    uint32_t found = 0;
    for (size_t i = 0; i < rest.size(); ++i) {
        if (rest[i].x < 3.0f)
            continue;
        ++found;
        float nearest = 1e9f;
        for (const auto& p : spike)
            nearest = std::fmin(nearest, distance(rest[i], {p[0], p[1], p[2]}));
        CHECK(nearest < 1e-4f);
        const Vertex& v = swapped.m->vertices[i];
        REQUIRE_EQ(v.part_count, 1u);
        const Part& part = swapped.m->parts[v.first_part];
        CHECK_EQ(part.joint, 1u);
        CHECK_EQ(part.weight, 1.0f);
        float p[3];
        transform(at[1], part.position, p);
        CHECK(distance(turned[i], {p[0], p[1], p[2]}) < 1e-5f);
    }
    CHECK_EQ(found, 4u);

    // Kept: its own flat triangles, at twice their size about their middle.
    piece = {};
    piece.corner = 8;
    piece.scale = 2.0f;
    const Model kept(b, root, 0, &o);
    CHECK_EQ(kept.triangles(), 16 * 12u + 12u);
    const auto points = posed(kept.m), normals = posed(kept.m, nullptr, true);
    for (size_t i = 0; i < points.size(); ++i)
        if (points[i].x > 2.5f) {
            const P q{points[i].x - 5, points[i].y, points[i].z};
            CHECK(distance({std::fabs(q.x), std::fabs(q.y), std::fabs(q.z)}, {2, 2, 2}) < 1e-4f);
            CHECK_NEAR(q.x * normals[i].x + q.y * normals[i].y + q.z * normals[i].z, 2.0f, 1e-3f);
        }

    // What it cannot do it refuses.
    sl_ninja_model* none_made = nullptr;
    piece.corner = 16;
    CHECK_EQ(sl_ninja_compile_chunk_smooth(b.src(), root, 0, &o, &none_made), SL_ERROR_INVALID_ARGUMENT);
    sl_ninja_smooth_piece both[2] = {};
    both[0].corner = 8, both[0].scale = 1.0f;
    both[1].corner = 9, both[1].scale = 1.0f;
    o.pieces = both;
    o.piece_count = 2;
    CHECK_EQ(sl_ninja_compile_chunk_smooth(b.src(), root, 0, &o, &none_made), SL_ERROR_INVALID_ARGUMENT);
    const uint32_t far_edge[2] = {0, 99};
    o.piece_count = 0;
    o.crisp_edges = far_edge;
    o.crisp_edge_count = 1;
    CHECK_EQ(sl_ninja_compile_chunk_smooth(b.src(), root, 0, &o, &none_made), SL_ERROR_INVALID_ARGUMENT);
    CHECK(none_made == nullptr);
}

TEST_CASE("kit ninja smooth: a lining is the surface again, further in and facing in, and bends with it") {
    Built b;
    const Tube t = tube(b.image);
    sl_ninja_smooth o = options(2);
    const Model plain(b, t.root, 0, &o);
    sl_ninja_smooth_lining lining{0, 0.125f, {}};
    o.linings = &lining;
    o.lining_count = 1;
    const Model lined(b, t.root, 0, &o);
    CHECK(lined.m->key != plain.m->key);
    CHECK_EQ(lined.triangles(), 2 * plain.triangles());
    REQUIRE_EQ(lined.m->vertices.size(), 2 * plain.m->vertices.size());
    const size_t n = plain.m->vertices.size();
    const auto rest = posed(lined.m), normals = posed(lined.m, nullptr, true);
    for (size_t i = 0; i < n; ++i) {
        float nearest = 1e9f;
        for (size_t k = 0; k < 2 * n; ++k) {
            const P in{rest[i].x - 0.125f * normals[i].x, rest[i].y - 0.125f * normals[i].y,
                       rest[i].z - 0.125f * normals[i].z};
            const P back{normals[k].x + normals[i].x, normals[k].y + normals[i].y, normals[k].z + normals[i].z};
            nearest = std::fmin(nearest, distance(rest[k], in) + distance(back, {0, 0, 0}));
        }
        CHECK(nearest < 1e-3f);
    }
    // Bent, it stays by the surface.
    const auto nodes = bent(lined.m);
    const auto turned = posed(lined.m, nodes.data());
    for (size_t k = n; k < 2 * n; ++k) {
        float nearest = 1e9f;
        for (size_t i = 0; i < n; ++i)
            nearest = std::fmin(nearest, distance(turned[k], turned[i]));
        CHECK(nearest < 0.3f);
    }
    // Lit as facing down, all of it; its points stay.
    lining.facing[1] = -2.0f;
    const Model down(b, t.root, 0, &o);
    CHECK(down.m->key != lined.m->key);
    const auto still = posed(down.m), faces = posed(down.m, nullptr, true);
    uint32_t facing_down = 0;
    for (size_t k = 0; k < still.size(); ++k)
        facing_down += distance(faces[k], {0, -1, 0}) < 1e-3f ? 1u : 0u;
    CHECK(facing_down >= n);
    float moved = 0.0f;
    for (size_t k = 0; k < still.size(); ++k) {
        float nearest = 1e9f;
        for (const P& q : rest)
            nearest = std::fmin(nearest, distance(still[k], q));
        moved = std::fmax(moved, nearest);
    }
    CHECK(moved < 1e-5f);
    sl_ninja_model* none_made = nullptr;
    const sl_ninja_smooth_lining bad[4] = {{99, 0.1f, {}}, {0, 0.0f, {}}, {0, NAN, {}}, {0, 0.1f, {0, NAN, 0}}};
    for (const sl_ninja_smooth_lining& l : bad) {
        o.linings = &l;
        CHECK_EQ(sl_ninja_compile_chunk_smooth(b.src(), t.root, 0, &o, &none_made), SL_ERROR_INVALID_ARGUMENT);
    }
    const sl_ninja_smooth_lining twice[2] = {{0, 0.1f, {}}, {1, 0.1f, {}}};
    o.linings = twice;
    o.lining_count = 2;
    CHECK_EQ(sl_ninja_compile_chunk_smooth(b.src(), t.root, 0, &o, &none_made), SL_ERROR_INVALID_ARGUMENT);
}

// A textured square on one node, corners 0 to 3.
uint32_t textured_square(Image& im) {
    const uint32_t m = model(im), v = im.at();
    vertices_29(im, 0, {{0, 0, 0}, {4, 0, 0}, {0, 4, 0}, {4, 4, 0}}, {0, 0, 1});
    vertices_end(im);
    const uint32_t p = im.at();
    strips(im, 0x41, 0, {{0, 0, 0, 1, 256, 0, 2, 0, 256, 3, 256, 256}}, 3);
    polygons_end(im);
    set_lists(im, m, v, p);
    return m;
}

TEST_CASE(
    "kit ninja smooth: fur is the textured surface again in layers, as long as its corners say, and bends with it") {
    Built b;
    const uint32_t m = textured_square(b.image); // corner 0 bare
    sl_ninja_smooth o = options(2, 0);
    const Model plain(b, m, SL_NINJA_COMPILE_MODEL, &o);
    const sl_ninja_smooth_hair hairs[3] = {{1, 1.0f}, {2, 1.0f}, {3, 0.5f}};
    sl_ninja_smooth_fur fur{0.5f, 4, 2.0f, {}, hairs, 3};
    o.fur = &fur;
    const Model furred(b, m, SL_NINJA_COMPILE_MODEL, &o);
    CHECK(furred.m->key != plain.m->key);
    REQUIRE_EQ(plain.m->sections.size(), size_t{1});
    REQUIRE_EQ(furred.m->sections.size(), size_t{2});
    CHECK_EQ(furred.m->counts.sections, 2u);
    // Every triangle here reaches a furred corner's share, so each layer is the whole surface.
    CHECK_EQ(furred.triangles(), 5 * plain.triangles());
    const auto rest = posed(furred.m);
    const Section& coat = furred.m->sections[1];
    float top = 0.0f;
    for (uint32_t i = 0; i < coat.vertex_count; ++i) {
        const Vertex& c = furred.m->vertices[coat.first_vertex + i];
        const P& q = rest[coat.first_vertex + i];
        CHECK(q.z >= -1e-5f);
        top = std::fmax(top, q.z);
        CHECK_EQ(c.colour[0], 255);
    }
    CHECK(top > 0.3f);
    CHECK(top < 0.5f + 1e-4f);
    // Fur at one corner alone: the bare part takes no layers, and where it ends no hair reaches one.
    fur.hairs = hairs + 2;
    fur.hair_count = 1;
    o.steps = 3;
    const Model patch(b, m, SL_NINJA_COMPILE_MODEL, &o);
    CHECK(patch.triangles() > 4 * plain.triangles());
    CHECK(patch.triangles() < 4 * furred.triangles());
    o.steps = 2;
    const auto flat = posed(patch.m);
    const Section& part = patch.m->sections[1];
    uint32_t bare = 0;
    for (uint32_t i = 0; i < part.vertex_count; ++i)
        bare += flat[part.first_vertex + i].z < 0.01f && patch.m->vertices[part.first_vertex + i].colour[3] == 255;
    CHECK(bare != 0u);
    fur.hairs = hairs;
    fur.hair_count = 3;
    // Leaning, its tips move along the surface and no further out.
    fur.lay[0] = 3.0f;
    const Model leaning(b, m, SL_NINJA_COMPILE_MODEL, &o);
    const auto leant = posed(leaning.m);
    REQUIRE_EQ(leant.size(), rest.size());
    float most = 0.0f;
    for (size_t i = 0; i < rest.size(); ++i) {
        CHECK(std::fabs(leant[i].z - rest[i].z) < 1e-5f);
        most = std::fmax(most, leant[i].x - rest[i].x);
    }
    CHECK(most > 0.2f);
    CHECK(leaning.m->key != furred.m->key);

    sl_ninja_model* none_made = nullptr;
    const sl_ninja_smooth_hair wrong[4][2] = {
        {{9, 1.0f}, {1, 1.0f}}, {{1, 1.0f}, {1, 1.0f}}, {{1, 1.5f}, {2, 1.0f}}, {{1, NAN}, {2, 1.0f}}};
    for (const auto& w : wrong) {
        const sl_ninja_smooth_fur bad{0.5f, 4, 2.0f, {}, w, 2};
        o.fur = &bad;
        CHECK_EQ(sl_ninja_compile_chunk_smooth(b.src(), m, SL_NINJA_COMPILE_MODEL, &o, &none_made),
                 SL_ERROR_INVALID_ARGUMENT);
    }
    const sl_ninja_smooth_fur bad[5] = {{0.0f, 4, 2.0f, {}, hairs, 3},
                                        {0.5f, 0, 2.0f, {}, hairs, 3},
                                        {0.5f, 33, 2.0f, {}, hairs, 3},
                                        {0.5f, 4, 0.0f, {}, hairs, 3},
                                        {0.5f, 4, 2.0f, {0, NAN, 0}, hairs, 3}};
    for (const sl_ninja_smooth_fur& f : bad) {
        o.fur = &f;
        CHECK_EQ(sl_ninja_compile_chunk_smooth(b.src(), m, SL_NINJA_COMPILE_MODEL, &o, &none_made),
                 SL_ERROR_INVALID_ARGUMENT);
    }
}

TEST_CASE("kit ninja smooth: a corner's skin slides, and the triangles at a lit corner lean towards the light") {
    Built b;
    const uint32_t m = textured_square(b.image);
    sl_ninja_smooth o = options(2);
    const Model plain(b, m, SL_NINJA_COMPILE_MODEL, &o);
    const sl_ninja_smooth_skin skins[2] = {{0, {0.25f, -0.5f}}, {0, {0.0f, 0.0f}}};
    o.skins = skins;
    o.skin_count = 1;
    const Model slid(b, m, SL_NINJA_COMPILE_MODEL, &o);
    CHECK(slid.m->key != plain.m->key);
    REQUIRE(slid.m->vertices.size() == plain.m->vertices.size());
    float most[2] = {}, least = 1.0f;
    for (size_t i = 0; i < slid.m->vertices.size(); ++i) {
        const float du = slid.m->vertices[i].uv[0] - plain.m->vertices[i].uv[0];
        const float dv = slid.m->vertices[i].uv[1] - plain.m->vertices[i].uv[1];
        CHECK_NEAR(dv, -2.0f * du, 1e-5f); // all of them by a share of the corner's
        most[0] = std::max(most[0], du);
        most[1] = std::min(most[1], dv);
        least = std::min(least, du);
    }
    CHECK_NEAR(most[0], 0.25f, 1e-5f);
    CHECK_NEAR(most[1], -0.5f, 1e-5f);
    CHECK_NEAR(least, 0.0f, 1e-5f);
    sl_ninja_model* made = nullptr;
    o.skin_count = 2; // the same corner twice
    CHECK_EQ(sl_ninja_compile_chunk_smooth(b.src(), m, SL_NINJA_COMPILE_MODEL, &o, &made), SL_ERROR_INVALID_ARGUMENT);
    o.skin_count = 0;

    const auto normal_of = [](const sl_ninja_model* model, size_t i) {
        const auto& part = model->parts[model->vertices[i].first_part];
        return P{part.normal[0], part.normal[1], part.normal[2]};
    };
    sl_ninja_smooth_light lights[1] = {{0, {1.0f, 0.0f, 0.0f}}};
    o.lights = lights;
    o.light_count = 1;
    const Model lit(b, m, SL_NINJA_COMPILE_MODEL, &o);
    CHECK(lit.m->key != plain.m->key);
    float lean = 0.0f;
    for (size_t i = 0; i < lit.m->vertices.size(); ++i) {
        const P was = normal_of(plain.m, i), is = normal_of(lit.m, i);
        CHECK_NEAR(is.x * is.x + is.y * is.y + is.z * is.z, 1.0f, 1e-4f);
        CHECK(is.x >= was.x - 1e-5f);
        lean = std::max(lean, is.x - was.x);
    }
    CHECK_NEAR(lean, std::sqrt(0.5f), 1e-3f); // half way between the flat square's own and the light's
    lights[0].corner = 99;
    CHECK_EQ(sl_ninja_compile_chunk_smooth(b.src(), m, SL_NINJA_COMPILE_MODEL, &o, &made), SL_ERROR_INVALID_ARGUMENT);
}

TEST_CASE("kit ninja smooth: fur is kept by the store") {
    Built b;
    const uint32_t root = textured_square(b.image);
    sl_ninja_smooth o = options(1, 0);
    const sl_ninja_smooth_hair hairs[1] = {{0, 1.0f}};
    const sl_ninja_smooth_fur fur{0.5f, 3, 2.0f, {}, hairs, 1};
    o.fur = &fur;
    const Model made(b, root, SL_NINJA_COMPILE_MODEL, &o);
    REQUIRE_EQ(made.m->coats.size(), size_t{1});
    std::vector<uint8_t> bytes(sl_ninja_model_write(made.m, nullptr, 0));
    REQUIRE_EQ(sl_ninja_model_write(made.m, bytes.data(), bytes.size()), bytes.size());
    sl_ninja_model* read = nullptr;
    REQUIRE_EQ(sl_ninja_model_read(bytes.data(), bytes.size(), &read), SL_OK);
    REQUIRE_EQ(read->coats.size(), size_t{1});
    CHECK_EQ(read->coats[0].of, 0u);
    CHECK_EQ(read->coats[0].tile, 2.0f);
    std::vector<uint8_t> again(sl_ninja_model_write(read, nullptr, 0));
    REQUIRE_EQ(again.size(), bytes.size());
    sl_ninja_model_write(read, again.data(), again.size());
    CHECK(again == bytes);
    sl_ninja_model_release(read);
}

TEST_CASE("kit ninja smooth: rounded texture coordinates keep their seams and stay in the picture") {
    Built b;
    Image& im = b.image;
    const uint32_t m = model(im), v = im.at();
    // Three by three points on a flat square, the middle one's coordinates off their middle.
    vertices_29(im, 0,
                {{0, 0, 0}, {1, 0, 0}, {2, 0, 0}, {0, 1, 0}, {1, 1, 0}, {2, 1, 0}, {0, 2, 0}, {1, 2, 0}, {2, 2, 0}},
                {0, 0, 1});
    vertices_end(im);
    const uint32_t p = im.at();
    im.u16(8), im.u16(1);
    strips(im, 0x41, 0,
           {{0, 0, 0, 3, 0, 128, 1, 128, 0, 4, 176, 176, 2, 256, 0, 5, 256, 128},
            {3, 0, 128, 6, 0, 256, 4, 176, 176, 7, 128, 256, 5, 256, 128, 8, 256, 256}},
           3);
    polygons_end(im);
    set_lists(im, m, v, p);
    sl_ninja_smooth o = options(2, 0);
    const Model split(b, m, SL_NINJA_COMPILE_MODEL, &o);
    o.smooth_texcoords = 1;
    const Model bends(b, m, SL_NINJA_COMPILE_MODEL, &o);
    CHECK(bends.m->key != split.m->key);
    REQUIRE_EQ(bends.m->vertices.size(), split.m->vertices.size());
    const auto points = posed(bends.m);
    float middle = 0.0f;
    for (size_t i = 0; i < points.size(); ++i) {
        const Vertex& w = bends.m->vertices[i];
        if (distance(points[i], {1, 1, 0}) < 1e-4f)
            middle = w.uv[0];
        if (std::fabs(points[i].x) < 1e-5f)
            CHECK_NEAR(w.uv[0], 0.0f, 1e-6f);
        if (std::fabs(points[i].y - 2.0f) < 1e-5f)
            CHECK_NEAR(w.uv[1], 1.0f, 1e-6f);
        CHECK((w.uv[0] >= 0.0f && w.uv[0] <= 1.0f && w.uv[1] >= 0.0f && w.uv[1] <= 1.0f));
    }
    CHECK(middle > 0.5f);
    CHECK(middle < 176.0f / 256.0f - 0.02f);
}

TEST_CASE("kit ninja smooth: a morph of a rounded model draws the rounded model of the blended records") {
    Library lib;
    Draw draw;
    Texture rgba;
    Built b;
    const uint32_t thin = tube(b.image).root, wide = tube(b.image, 1.5f).root, blend = tube(b.image, 1.125f).root;
    const sl_ninja_smooth two = options(2);
    for (const uint32_t flags : {0u, uint32_t{SL_NINJA_COMPILE_MOTION}}) {
        const Model base(b, thin, flags, &two), expected(b, blend, flags, &two), same(b, thin, flags, nullptr),
            grown(b, wide, flags, nullptr);
        // As a game's package holds it: written and read back.
        std::vector<uint8_t> bytes(sl_ninja_model_write(base.m, nullptr, 0));
        REQUIRE_EQ(sl_ninja_model_write(base.m, bytes.data(), bytes.size()), bytes.size());
        sl_ninja_model* stored = nullptr;
        REQUIRE_EQ(sl_ninja_model_read(bytes.data(), bytes.size(), &stored), SL_OK);
        for (const sl_ninja_model* from :
             {static_cast<const sl_ninja_model*>(base.m), static_cast<const sl_ninja_model*>(stored)}) {
            // A key may be rounded too, the base itself among them: its records are the tree's all the same.
            const Model round_grown(b, wide, flags, &two);
            const bool rounded_keys = from == stored;
            const sl_ninja_model* keys[2] = {rounded_keys ? from : same.m, rounded_keys ? round_grown.m : grown.m};
            sl_ninja_morph_desc md{};
            md.base = from;
            md.keys = keys;
            md.key_count = 2;
            md.flags = SL_NINJA_MORPH_NORMALIZE;
            sl_ninja_morph* morph = nullptr;
            REQUIRE_EQ(sl_ninja_morph_create(&md, &morph), SL_OK);
            sl_ninja_morph_counts counts{};
            CHECK_EQ(sl_ninja_morph_get_counts(morph, &counts), SL_OK);
            CHECK_EQ(counts.unmatched_nodes, 0u);
            CHECK(counts.vertices > 100u);
            const auto nodes = bent(from);
            std::vector<sl_mat34> at(2);
            REQUIRE_EQ(sl_ninja_pose(from, nodes.data(), nullptr, at.data(), 2), 2u);
            const float weights[2] = {0.75f, 0.25f};
            sl_ninja_chunk_desc d{};
            d.matrices = at.data();
            d.matrix_count = 2;
            d.textures = &rgba.entry;
            d.texture_count = 1;
            d.environment = &identity;
            const Frame wanted(draw.get(), expected.m, d);
            d.morph = morph;
            d.morph_weights = weights;
            d.morph_weight_count = 2;
            const Frame drawn(draw.get(), from, d);
            REQUIRE_EQ(wanted.result, SL_OK);
            REQUIRE_EQ(drawn.result, SL_OK);
            REQUIRE_EQ(drawn.capture().triangle_count, wanted.capture().triangle_count);
            CHECK_EQ(drawn.capture().triangle_count, 16 * 24u);
            float off = 0.0f;
            for (uint32_t t = 0; t < drawn.capture().triangle_count; ++t)
                for (int k = 0; k < 3; ++k)
                    for (int c = 0; c < 3; ++c)
                        off = std::fmax(off, std::fabs(drawn.capture().triangles[t].v[k].clip[c] -
                                                       wanted.capture().triangles[t].v[k].clip[c]));
            CHECK(off < 1e-4f);
            sl_ninja_morph_destroy(morph);
        }
        sl_ninja_model_release(stored);
    }
}

TEST_CASE("kit ninja smooth: a shape of a rounded model draws the rounded model of the blended keys") {
    Library lib;
    Draw draw;
    Texture rgba;
    Built b;
    const uint32_t thin = tube(b.image).root, wide = tube(b.image, 1.5f).root, blend = tube(b.image, 1.125f).root;
    const sl_ninja_smooth two = options(2);
    const uint32_t flags = SL_NINJA_COMPILE_MOTION;
    const Model base(b, thin, flags, &two), expected(b, blend, flags, &two), same(b, thin, flags, nullptr),
        grown(b, wide, flags, nullptr);
    // A face's motion: each node's records at frame 0 as they are, at frame 8 the wide tube's.
    std::vector<float> records[2][2];
    const Model* const sources[2] = {&same, &grown};
    for (int k = 0; k < 2; ++k)
        for (const Term& t : sources[k]->m->terms)
            records[k][t.node].insert(records[k][t.node].end(), t.position, t.position + 3);
    sl_ninja_shape_key keys[2][2];
    sl_ninja_shape_row rows[2]{};
    for (int n = 0; n < 2; ++n) {
        keys[n][0] = {0, records[0][n].data()};
        keys[n][1] = {8, records[1][n].data()};
        rows[n].positions = keys[n];
        rows[n].position_count = 2;
    }
    sl_ninja_shape_desc sd{};
    sd.base = base.m;
    sd.rows = rows;
    sd.row_count = 2;
    sl_ninja_shape* shape = nullptr;
    REQUIRE_EQ(sl_ninja_shape_create(&sd, &shape), SL_OK);
    float weights[2] = {};
    REQUIRE_EQ(sl_ninja_shape_weights(shape, 2.0f, weights, 2), 2u);
    CHECK_NEAR(weights[1], 0.25f, 1e-6f);
    const auto nodes = bent(base.m);
    std::vector<sl_mat34> at(2);
    REQUIRE_EQ(sl_ninja_pose(base.m, nodes.data(), nullptr, at.data(), 2), 2u);
    sl_ninja_chunk_desc d{};
    d.matrices = at.data();
    d.matrix_count = 2;
    d.textures = &rgba.entry;
    d.texture_count = 1;
    d.environment = &identity;
    const Frame wanted(draw.get(), expected.m, d);
    d.morph = sl_ninja_shape_morph(shape);
    d.morph_weights = weights;
    d.morph_weight_count = 2;
    const Frame drawn(draw.get(), base.m, d);
    REQUIRE_EQ(wanted.result, SL_OK);
    REQUIRE_EQ(drawn.result, SL_OK);
    REQUIRE_EQ(drawn.capture().triangle_count, wanted.capture().triangle_count);
    CHECK_EQ(drawn.capture().triangle_count, 16 * 24u);
    float off = 0.0f;
    for (uint32_t t = 0; t < drawn.capture().triangle_count; ++t)
        for (int k = 0; k < 3; ++k)
            for (int c = 0; c < 3; ++c)
                off = std::fmax(off, std::fabs(drawn.capture().triangles[t].v[k].clip[c] -
                                               wanted.capture().triangles[t].v[k].clip[c]));
    CHECK(off < 1e-4f);
    sl_ninja_shape_destroy(shape);
}

TEST_CASE("kit ninja smooth: bad options are refused") {
    Built b;
    const uint32_t m = cube(b.image);
    sl_ninja_model* out = nullptr;
    CHECK_EQ(sl_ninja_compile_chunk_smooth(b.src(), m, SL_NINJA_COMPILE_MODEL, nullptr, &out),
             SL_ERROR_INVALID_ARGUMENT);
    for (int bad = 0; bad < 8; ++bad) {
        sl_ninja_smooth o = options(2);
        if (bad == 0)
            o.steps = 0;
        else if (bad == 1)
            o.steps = 4;
        else if (bad == 2)
            o.cage_passes = 17;
        else if (bad == 3)
            o.cage_amount = NAN;
        else if (bad == 4)
            o.max_joints = 0;
        else if (bad == 5)
            o.max_joints = 33;
        else if (bad == 6)
            o.sharp_angle = 361.0f;
        else
            o.sharp_faces = 2;
        CHECK_EQ(sl_ninja_compile_chunk_smooth(b.src(), m, SL_NINJA_COMPILE_MODEL, &o, &out),
                 SL_ERROR_INVALID_ARGUMENT);
        CHECK(out == nullptr);
    }
}
