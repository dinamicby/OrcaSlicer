#ifndef slic3r_BridgeWallAnchors_hpp_
#define slic3r_BridgeWallAnchors_hpp_

#include "AABBTreeLines.hpp"
#include "ExtrusionEntity.hpp"
#include "PrintConfig.hpp"

namespace Slic3r {

class PrintObject;

inline int bridge_anchor_count(const PrintRegionConfig &config)
{
    return std::min(config.bridge_anchor_walls.value, std::max(0, config.wall_loops.value - 2));
}

bool has_bridge_wall_anchors(const PrintObject &object);

struct BridgeAnchorSegment
{
    ExtrusionPath path;
    bool          inside;
};

using BridgeAnchorBoundary = AABBTreeLines::LinesDistancer<Line>;
std::vector<BridgeAnchorSegment> split_at_bridge_anchors(const ExtrusionPath &path, const BridgeAnchorBoundary &boundary);

} // namespace Slic3r

#endif
