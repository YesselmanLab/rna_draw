/**
 * @file pseudoknot_validate.cpp
 * @brief Implements `pseudoknot_validate.hpp`, following
 *        `rna_draw/layout/pseudoknot/validate.py`.
 */

#include "rna_layout/pseudoknot_validate.hpp"

#include <variant>

#include "rna_layout/overlap_geometry.hpp"

namespace rna_layout::pseudoknot {

using overlap::Capsule;
using overlap::Disk;
using overlap::Primitive;

namespace {

/// `_vertex_id`: the real nucleotide at the two ends, else synthetic.
int vertex_id(int k, int n_points, const RoutedLine& line, int line_uid) {
  if (k == 0) {
    return line.i;
  }
  if (k == n_points - 1) {
    return line.j;
  }
  return -(synthetic_id_base + line_uid * 1000 + k);
}

overlap::SegmentGeom segment_geom(const Capsule& capsule) {
  return {capsule.x0, capsule.y0, capsule.x1, capsule.y1, capsule.half_width};
}

/// `_overlap_depth`: whether @p segment overlaps @p other beyond @p tol.
bool overlaps(const Capsule& segment, const Primitive& other, double tol) {
  if (const auto* disk = std::get_if<Disk>(&other)) {
    return overlap::disk_capsule_overlap({disk->cx, disk->cy, disk->radius}, segment_geom(segment),
                                         tol)
        .has_value();
  }
  return overlap::capsule_capsule_overlap(segment_geom(segment),
                                          segment_geom(std::get<Capsule>(other)), tol)
      .has_value();
}

}  // namespace

std::vector<Capsule> polyline_capsules(const RoutedLine& line, double half_width, int line_uid) {
  const int n_points = static_cast<int>(line.points.size());
  std::vector<Capsule> capsules;
  for (int k = 0; k + 1 < n_points; ++k) {
    const Vec2 start = line.points[k];
    const Vec2 end = line.points[k + 1];
    capsules.push_back(Capsule{
        {overlap::PrimKind::pkline, line_uid * 1000 + k},
        start.x,
        start.y,
        end.x,
        end.y,
        half_width,
        {vertex_id(k, n_points, line, line_uid), vertex_id(k + 1, n_points, line, line_uid)}});
  }
  return capsules;
}

bool capsule_is_clean(const Capsule& segment, const std::vector<Primitive>& candidates,
                      const std::vector<int>& pair_map, double tol) {
  const Primitive wrapped{segment};
  for (const Primitive& other : candidates) {
    if (overlap::is_excluded(wrapped, other, pair_map)) {
      continue;
    }
    if (overlaps(segment, other, tol)) {
      return false;
    }
  }
  return true;
}

bool polyline_is_clean(const std::vector<Capsule>& segments, const Obstacles& obstacles) {
  // Python tests base + committed, then the siblings; a pure predicate, so
  // checking the three lists in turn gives the same answer.
  const std::vector<int>& pair_map = *obstacles.pair_map;
  for (std::size_t index = 0; index < segments.size(); ++index) {
    std::vector<Primitive> siblings;
    for (std::size_t pos = 0; pos < segments.size(); ++pos) {
      if (pos != index) {
        siblings.emplace_back(segments[pos]);
      }
    }
    const Capsule& segment = segments[index];
    if (!capsule_is_clean(segment, *obstacles.base, pair_map, obstacles.tol) ||
        !capsule_is_clean(segment, *obstacles.committed, pair_map, obstacles.tol) ||
        !capsule_is_clean(segment, siblings, pair_map, obstacles.tol)) {
      return false;
    }
  }
  return true;
}

std::vector<Primitive> as_primitives(const std::vector<Capsule>& capsules) {
  return {capsules.begin(), capsules.end()};
}

}  // namespace rna_layout::pseudoknot
