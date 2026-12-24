#include "BridgeWallAnchors.hpp"
#include "ClipperUtils.hpp"
#include "Layer.hpp"
#include "Print.hpp"

#include <oneapi/tbb/parallel_for.h>
#include <map>
#include <optional>

namespace Slic3r {

bool has_bridge_wall_anchors(const PrintObject &object)
{
    if (!object.shared_regions() || object.print()->config().spiral_mode)
        return false;
    for (size_t i = 0; i < object.num_printing_regions(); ++i)
        if (bridge_anchor_count(object.printing_region(i).config()) > 0)
            return true;
    return false;
}

// Protype: walk in source order. The same cut point ends one piece and starts the next.
std::vector<BridgeAnchorSegment> split_at_bridge_anchors(const ExtrusionPath &path, const BridgeAnchorBoundary &boundary)
{
    std::vector<BridgeAnchorSegment> result;
    const auto &points = path.polyline.points;
    for (size_t i = 1; i < points.size(); ++i) {
        const Line line(points[i - 1].to_point(), points[i].to_point());
        if (line.a == line.b)
            continue;
        Point      start = line.a;
        auto emit = [&](const Point &end) {
            if (start == end)
                return;
            const bool inside = boundary.outside(start + (end - start) / 2) <= 0;
            if (result.empty() || result.back().inside != inside) {
                result.push_back({ExtrusionPath(Polyline3(), path), inside});
                result.back().path.polyline.points.emplace_back(start, points[i - 1].z());
            }
            result.back().path.polyline.points.emplace_back(end, points[i].z());
            start = end;
        };
        for (const auto &hit : boundary.intersections_with_line<true>(line))
            emit(hit.first);
        emit(line.b);
    }
    return result;
}

namespace {

struct BridgeCut
{
    LayerRegion *region;
    size_t       surface;
    float        spacing;
    ExPolygons   zone;
    ExPolygons   freed;
    ExPolygons   reserved;
};

// Compatible regions share perimeters. Only the boundary with another region needs clearance.
struct WallCut
{
    const BridgeCut &area;
    ExPolygons       neighbors;
    std::map<coord_t, BridgeAnchorBoundary> boundaries;

    explicit WallCut(const BridgeCut &cut) : area(cut)
    {
        for (const LayerRegion *other : area.region->layer()->regions())
            if (other != area.region)
                append(neighbors, to_expolygons(other->slices.surfaces));
    }

    const BridgeAnchorBoundary &boundary(const ExtrusionPath &path)
    {
        // Arachne can vary the width along one loop. Reuse the boundary for equal widths.
        const coord_t radius = neighbors.empty() ? 0 : scaled<coord_t>(0.5f * path.width);
        auto it = boundaries.find(radius);
        if (it == boundaries.end()) {
            Lines lines = radius == 0 ? to_lines(area.zone) : to_lines(diff_ex(area.zone, offset_ex(neighbors, float(radius))));
            it = boundaries.try_emplace(radius, std::move(lines)).first;
        }
        return it->second;
    }

    bool may_drop(const ExtrusionMultiPath &arc) const
    {
        if (!area.reserved.empty() && !intersection_pl(arc.as_polylines(), area.reserved).empty())
            return false;
        return neighbors.empty() || intersection_ex(arc.polygons_covered_by_width(), neighbors).empty();
    }
};

using LayerCuts = std::vector<BridgeCut>;

ExPolygons solid_below(const Layer &lower)
{
    ExPolygons sparse;
    for (const LayerRegion *region : lower.regions()) {
        if (region->region().config().sparse_infill_density.value >= 100.)
            continue;
        ExPolygons fill = to_expolygons(region->fill_surfaces.filter_by_types({stInternal, stInternalVoid}));
        append(fill, region->bridge_ensuring_areas);
        append(sparse, intersection_ex(fill, region->fill_no_overlap_expolygons));
    }
    return diff_ex(lower.lslices, sparse);
}

LayerCuts find_zones(Layer &layer, ExPolygons &solid_for_flow)
{
    LayerCuts cuts;
    std::optional<ExPolygons> solid;
    for (LayerRegion *region : layer.regions()) {
        const int count = bridge_anchor_count(region->region().config());
        if (count <= 0 || region->fill_no_overlap_expolygons.empty())
            continue;
        const Surfaces &surfaces = region->fill_surfaces.surfaces;
        for (size_t i = 0; i < surfaces.size(); ++i) {
            if (!surfaces[i].is_bridge())
                continue;
            if (!solid)
                solid = solid_below(*layer.lower_layer);
            const float p = region->flow(frPerimeter).scaled_spacing();
            // Protype: an external bridge may have expanded past a wide support into a second sparse pocket.
            const auto &support = surfaces[i].is_internal_bridge() ? *solid : layer.lower_layer->lslices;
            ExPolygons open = diff_ex(intersection_ex(surfaces[i].expolygon, region->fill_no_overlap_expolygons), support);
            open.erase(std::remove_if(open.begin(), open.end(), [p](const ExPolygon &part) {
                return offset_ex(part, -p).empty();
            }), open.end());
            if (open.empty())
                continue;

            const float reach = count * p;
            ExPolygons zone = intersection_ex(offset_ex(open, reach, ClipperLib::jtMiter, 3.),
                                               offset_ex(*solid, reach, ClipperLib::jtMiter, 3.));
            if (layer.regions().size() > 1)
                zone = intersection_ex(region->slices.surfaces, zone);
            if (!zone.empty())
                cuts.push_back({region, i, p, std::move(zone), {}, {}});
        }
    }
    if (!cuts.empty())
        solid_for_flow = std::move(*solid);
    return cuts;
}

// Protype: keep adjacent width and overhang changes together, including across the old loop origin.
bool cut_wall(const ExtrusionEntity &entity, WallCut &cut, ExtrusionEntityCollection &kept, Polygons &removed)
{
    std::vector<ExtrusionPaths> runs;
    bool changed = false;
    auto split = [&](const ExtrusionPath &path) {
        for (auto &piece : split_at_bridge_anchors(path, cut.boundary(path))) {
            if (piece.inside) {
                changed = true;
                piece.path.polygons_covered_by_spacing(removed, 0.f);
            } else {
                if (runs.empty() || runs.back().back().last_point() != piece.path.first_point())
                    runs.emplace_back();
                runs.back().push_back(std::move(piece.path));
            }
        }
    };
    if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(&entity)) {
        for (const auto &path : loop->paths)
            split(path);
    } else if (const auto *multi = dynamic_cast<const ExtrusionMultiPath *>(&entity)) {
        for (const auto &path : multi->paths)
            split(path);
    } else if (const auto *path = dynamic_cast<const ExtrusionPath *>(&entity))
        split(*path);
    if (!changed)
        return false;

    if (entity.is_loop() && runs.size() > 1 && runs.back().back().last_point() == runs.front().front().first_point()) {
        append(runs.back(), std::move(runs.front()));
        runs.front() = std::move(runs.back());
        runs.pop_back();
    }
    for (auto &run : runs) {
        auto arc = std::make_unique<ExtrusionMultiPath>();
        arc->paths = std::move(run);
        if (arc->length() < 2. * scale_(arc->paths.front().width) && cut.may_drop(*arc)) {
            arc->polygons_covered_by_spacing(removed, 0.f);
            continue;
        }
        arc->inset_idx = entity.inset_idx;
        arc->set_reverse();
        kept.entities.push_back(arc.release());
    }
    return true;
}

void cut_walls(ExtrusionEntityCollection &walls, WallCut &cut, Polygons &removed)
{
    auto &entities = walls.entities;
    for (size_t i = 0; i < entities.size();) {
        ExtrusionEntity *entity = entities[i];
        ExtrusionEntityCollection kept;
        if (auto *group = dynamic_cast<ExtrusionEntityCollection *>(entity)) {
            cut_walls(*group, cut, removed);
            if (!group->empty()) {
                ++i;
                continue;
            }
        } else if (entity->inset_idx < 2 || !cut_wall(*entity, cut, kept, removed)) {
            ++i;
            continue;
        }
        delete entity;
        entities.erase(entities.begin() + i);
        entities.insert(entities.begin() + i, kept.entities.begin(), kept.entities.end());
        i += kept.entities.size();
        kept.entities.clear();
    }
}

void cut_layer(LayerCuts &cuts)
{
    for (BridgeCut &cut : cuts) {
        if (cut.zone.empty())
            continue;
        WallCut wall_cut(cut);
        Polygons removed;
        // Protype: the owner of compatible walls may be a different region.
        for (LayerRegion *owner : cut.region->layer()->regions())
            if (owner == cut.region || Layer::is_perimeter_compatible(owner->region(), cut.region->region()))
                cut_walls(owner->perimeters, wall_cut, removed);
        if (!removed.empty()) {
            cut.freed = closing_ex(union_ex(removed), 0.25f * cut.spacing, ClipperLib::jtMiter, 3.);
            if (cut.region->layer()->regions().size() > 1)
                cut.freed = intersection_ex(cut.region->slices.surfaces, cut.freed);
        }
    }
}

void grow_bridge(BridgeCut &cut)
{
    if (cut.freed.empty())
        return;
    LayerRegion &region = *cut.region;
    const float p = cut.spacing;
    const auto &config = region.region().config();
    const Surface &bridge = region.fill_surfaces.surfaces[cut.surface];
    const auto &object = region.layer()->object()->config();
    const bool thick = bridge.is_internal_bridge() ? object.thick_internal_bridges : object.thick_bridges;
    const float pitch = region.bridging_flow(frSolidInfill, thick).scaled_spacing();
    // Protype: rectilinear turns are inset by half the bridge spacing.
    const double base = 0.5 * (region.flow(frPerimeter).spacing() + region.flow(frSolidInfill).spacing());
    float overlap = float(scale_(config.infill_wall_overlap.get_abs_value(base))) +
                    0.5f * std::max(0.f, pitch - p);
    // Protype: precise outer walls shift the lid stack by a full bead correction in Classic, half in Arachne.
    if (bridge.is_external() && config.precise_outer_wall && config.wall_sequence == WallSequence::InnerOuter)
        overlap += (region.flow(frPerimeter).scaled_width() - p) *
                   (object.wall_generator == PerimeterGeneratorType::Arachne ? 0.5f : 1.f);
    ExPolygons room = offset_ex(cut.freed, std::min(overlap, 0.49f * p), ClipperLib::jtMiter, 3.);
    if (region.layer()->regions().size() > 1)
        room = intersection_ex(region.slices.surfaces, room);

    auto join = [p](const ExPolygons &a, const ExPolygons &b) {
        // Protype: close narrow gaps only where the new room meets the original fill. "near" is a macro in windows.h.
        const ExPolygons around = offset_ex(b, 0.5f * p, ClipperLib::jtMiter, 3.);
        return union_ex(a, closing_ex(union_ex(intersection_ex(a, around), b), 0.25f * p, ClipperLib::jtMiter, 3.));
    };
    region.fill_no_overlap_expolygons = join(region.fill_no_overlap_expolygons, cut.freed);
    region.fill_expolygons = join(region.fill_expolygons, room);
    region.bridge_anchor_areas = union_ex(region.bridge_anchor_areas, cut.freed);

    Surface &surface = region.fill_surfaces.surfaces[cut.surface];
    ExPolygons expanded = join({surface.expolygon}, room);
    if (!expanded.empty()) {
        surface.expolygon = std::move(expanded.back());
        expanded.pop_back();
        if (!expanded.empty()) {
            Surface prototype(surface, {});
            region.fill_surfaces.append(std::move(expanded), prototype);
        }
    }
}

} // namespace

void PrintObject::anchor_bridges_on_walls()
{
    if (!has_bridge_wall_anchors(*this) || m_layers.size() < 2)
        return;

    // Snapshot the lower layer before adjacent layers start growing their fill in parallel.
    std::vector<LayerCuts> cuts(m_layers.size());
    std::vector<ExPolygons> solids(m_layers.size());
    tbb::parallel_for(size_t(1), m_layers.size(), [&](size_t i) {
        m_print->throw_if_canceled();
        cuts[i] = find_zones(*m_layers[i], solids[i]);
    });

    // Protype: only consecutive candidates need the actual footprints before the parallel pass.
    for (size_t i = 2; i < cuts.size(); ++i) {
        if (cuts[i - 1].empty() || cuts[i].empty())
            continue;
        m_print->throw_if_canceled();
        cut_layer(cuts[i - 1]);
        ExPolygons below;
        for (const BridgeCut &previous : cuts[i - 1])
            append(below, previous.freed);
        if (!below.empty()) {
            for (BridgeCut &current : cuts[i]) {
                current.reserved = offset_ex(below, current.spacing, ClipperLib::jtMiter, 3.);
                current.zone = diff_ex(current.zone, current.reserved);
            }
        }
    }
    tbb::parallel_for(size_t(1), m_layers.size(), [&](size_t i) {
        m_print->throw_if_canceled();
        if (i + 1 == cuts.size() || cuts[i + 1].empty())
            cut_layer(cuts[i]);
        for (BridgeCut &cut : cuts[i])
            grow_bridge(cut);
        for (LayerRegion *region : m_layers[i]->regions()) {
            const ExPolygons &freed = region->bridge_anchor_areas;
            if (freed.empty())
                continue;
            // Free tips can run into the wall overlap. Clip those too, without extending into the span.
            const float reach = 0.5f * region->flow(frPerimeter).scaled_spacing();
            const ExPolygons overlap = diff_ex(offset_ex(freed, reach), region->fill_no_overlap_expolygons);
            region->bridge_anchor_support = intersection_ex(union_ex(freed, overlap), solids[i]);
        }
        for (LayerRegion *region : m_layers[i - 1]->regions())
            clear_and_shrink(region->bridge_ensuring_areas);
    });
}

} // namespace Slic3r
