// Protype: arcs of an Auto external loop split into early and late parts (wall_sequence = auto).
// The support generators and small_perimeter_speed must see the parent loop, not the open arcs.
#include <catch2/catch.hpp>

#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/Print.hpp"

#include "test_data.hpp"

using namespace Slic3r;
using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

namespace {

ExtrusionLoopArc make_arc(const Points &points, double loop_length, ExtrusionLoopRole role = elrDefault, bool late = false)
{
    ExtrusionLoopArc arc(loop_length, role, late);
    arc.paths.emplace_back(ExtrusionPath(erExternalPerimeter, 0.1, 0.45f, 0.2f));
    arc.paths.back().polyline.points = points;
    return arc;
}

Point mm(double x, double y) { return Point::new_scale(x, y); }

// A 20 x 20 mm square loop, counter-clockwise from (0, 0), cut at the middle of its top and bottom edges.
// arcs[0]: bottom middle -> right edge -> top middle; arcs[1]: top middle -> left edge -> bottom middle.
std::vector<ExtrusionLoopArc> square_arcs(double loop_length = scale_(80.))
{
    return {
        make_arc({ mm(10, 0), mm(20, 0), mm(20, 20), mm(10, 20) }, loop_length, elrDefault, false),
        make_arc({ mm(10, 20), mm(0, 20), mm(0, 0), mm(10, 0) }, loop_length, elrDefault, true),
    };
}

std::vector<const ExtrusionLoopArc*> pointers(const std::vector<ExtrusionLoopArc> &arcs)
{
    std::vector<const ExtrusionLoopArc*> out;
    for (const ExtrusionLoopArc &arc : arcs)
        out.push_back(&arc);
    return out;
}

void collect_arcs(const ExtrusionEntityCollection &collection, std::vector<const ExtrusionLoopArc*> &arcs)
{
    for (const ExtrusionEntity *entity : collection.entities)
        if (const auto *child = dynamic_cast<const ExtrusionEntityCollection*>(entity))
            collect_arcs(*child, arcs);
        else if (const auto *arc = dynamic_cast<const ExtrusionLoopArc*>(entity))
            arcs.push_back(arc);
}

void collect_loops(const ExtrusionEntityCollection &collection, std::vector<const ExtrusionLoop*> &loops)
{
    for (const ExtrusionEntity *entity : collection.entities)
        if (const auto *child = dynamic_cast<const ExtrusionEntityCollection*>(entity))
            collect_loops(*child, loops);
        else if (const auto *loop = dynamic_cast<const ExtrusionLoop*>(entity))
            loops.push_back(loop);
}

} // namespace

TEST_CASE("Auto wall arcs: chained back into their parent loop", "[AutoWallArcs]")
{
    std::vector<ExtrusionLoopArc> arcs = square_arcs();

    SECTION("Arcs printed late-first still chain in loop order") {
        std::swap(arcs[0], arcs[1]);
        const auto chains = chain_loop_arcs(pointers(arcs));
        REQUIRE(chains.size() == 1);
        CHECK(chains.front().closed);
        CHECK(chains.front().arcs == std::vector<size_t>{ 0, 1 });
    }
    SECTION("A missing arc leaves an open chain") {
        arcs.pop_back();
        const auto chains = chain_loop_arcs(pointers(arcs));
        REQUIRE(chains.size() == 1);
        CHECK_FALSE(chains.front().closed);
    }
    SECTION("Arcs of different loops that touch at a point stay apart") {
        std::vector<ExtrusionLoopArc> other = square_arcs(scale_(81.));
        std::vector<ExtrusionLoopArc> all{ arcs[0], other[1], other[0], arcs[1] };
        const auto chains = chain_loop_arcs(pointers(all));
        REQUIRE(chains.size() == 2);
        CHECK(chains[0].closed);
        CHECK(chains[1].closed);
        CHECK(chains[0].arcs == std::vector<size_t>{ 0, 3 });
        CHECK(chains[1].arcs == std::vector<size_t>{ 1, 2 });
    }
}

TEST_CASE("Auto wall arcs: a cut inside a bridge span keeps the bridge whole", "[AutoWallArcs]")
{
    // Two pillars under the left and right sides of the square: the top and bottom edges bridge 14 mm between them.
    // Both arcs are cut at the middle of those spans.
    const Polygons supported{
        Polygon{ mm(-1, -1), mm(3, -1), mm(3, 21), mm(-1, 21) },
        Polygon{ mm(17, -1), mm(21, -1), mm(21, 21), mm(17, 21) },
    };
    std::vector<ExtrusionLoopArc> arcs = square_arcs();
    ExtrusionEntityCollection perimeters;
    for (ExtrusionLoopArc &arc : arcs)
        perimeters.append(arc);

    auto spans = [](const Polylines &polylines) {
        std::vector<double> out;
        for (const Polyline &polyline : polylines) {
            CHECK(polyline.is_straight());
            out.push_back(unscale<double>(polyline.length()));
        }
        std::sort(out.begin(), out.end());
        return out;
    };

    // Before: each arc was clipped on its own, and every span ended at the cut in mid air.
    const std::vector<double> open_arcs = spans(diff_pl(perimeters.as_polylines(), supported));
    REQUIRE(open_arcs.size() == 4);
    CHECK_THAT(open_arcs.front(), WithinAbs(7., 1e-6));

    // Now: two whole 14 mm spans, each supported at both ends, as for the uncut loop.
    const std::vector<double> joined = spans(perimeters_outside(perimeters, supported));
    REQUIRE(joined.size() == 2);
    CHECK_THAT(joined[0], WithinAbs(14., 1e-6));
    CHECK_THAT(joined[1], WithinAbs(14., 1e-6));

    ExtrusionEntityCollection whole;
    ExtrusionPath path(erExternalPerimeter, 0.1, 0.45f, 0.2f);
    path.polyline.points = { mm(0, 0), mm(20, 0), mm(20, 20), mm(0, 20), mm(0, 0) };
    whole.append(ExtrusionLoop(std::move(path)));
    const std::vector<double> loop = spans(perimeters_outside(whole, supported));
    // The uncut loop starts at a corner, on a pillar: the same two spans.
    CHECK(loop == joined);
    // Without arcs the result is the plain clip, point for point.
    CHECK(perimeters_outside(whole, supported) == diff_pl(whole.as_polylines(), supported));
}

TEST_CASE("Auto wall arcs: small_perimeter_speed sees the simplified loop length", "[AutoWallArcs]")
{
    // A 20 x 20 x 10 mm block with an R8 cylinder on top, its axis 4 mm in from the +X face: a third of the first
    // cylinder layer hangs past the block, so Auto splits that loop into arcs.
    TriangleMesh mesh = make_cube(20., 20., 10.);
    TriangleMesh cylinder = make_cylinder(8., 10.);
    cylinder.translate(16.f, 10.f, 10.f);
    mesh.merge(cylinder);

    const std::string generator = GENERATE(std::string("classic"), std::string("arachne"));
    CAPTURE(generator);
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        { "wall_sequence",   "auto" },
        { "wall_generator",  generator },
        { "layer_height",    0.2 },
        // Coarse enough for the simplification to shorten the round wall noticeably.
        { "resolution",      0.1 },
    });
    // Test::init_print() arranges the model on an infinite bed, which throws "Objects could not fit on the bed" in
    // this fork for every test; place the single object by hand instead.
    Model model;
    ModelObject *object = model.add_object();
    object->name = "block_with_cylinder.stl";
    object->add_volume(std::move(mesh));
    object->add_instance()->set_offset(Vec3d(100., 100., 0.));
    object->ensure_on_bed();
    Print print;
    print.auto_assign_extruders(object);
    print.apply(model, config);
    print.set_status_silent();
    print.process();

    size_t layers_with_arcs = 0;
    for (const Layer *layer : print.objects().front()->layers()) {
        std::vector<const ExtrusionLoopArc*> arcs;
        for (const LayerRegion *layerm : layer->regions())
            collect_arcs(layerm->perimeters, arcs);
        if (arcs.empty())
            continue;
        ++ layers_with_arcs;
        CAPTURE(layer->print_z);
        for (const ExtrusionLoopArcChain &chain : chain_loop_arcs(arcs)) {
            REQUIRE(chain.closed);
            double length = 0.;
            for (size_t idx : chain.arcs)
                length += arcs[idx]->length();
            for (size_t idx : chain.arcs)
                CHECK_THAT(arcs[idx]->loop_length, WithinRel(length, 1e-12));
        }

        // The same wall on the next layer is a whole loop of about the same length.
        const Layer *upper = layer->upper_layer;
        REQUIRE(upper != nullptr);
        std::vector<const ExtrusionLoop*> loops;
        for (const LayerRegion *layerm : upper->regions())
            collect_loops(layerm->perimeters, loops);
        double outer = 0.;
        for (const ExtrusionLoop *loop : loops)
            if (loop->role() == erExternalPerimeter || loop->role() == erOverhangPerimeter)
                outer = std::max(outer, loop->length());
        CHECK_THAT(arcs.front()->loop_length, WithinRel(outer, 0.01));
    }
    CHECK(layers_with_arcs > 0);
}
