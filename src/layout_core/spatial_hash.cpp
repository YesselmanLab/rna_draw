/**
 * @file spatial_hash.cpp
 * @brief Implements `spatial_hash.hpp` -- port of `rna_draw/spatial_hash.py:33-113`.
 */

#include "rna_layout/spatial_hash.hpp"

#include <algorithm>
#include <cmath>
#include <optional>
#include <tuple>

namespace rna_layout::overlap {

namespace {

/// Collects candidate pairs one item at a time, in ascending item order, and
/// drops a partner the item already met in another cell. Replaces a sort of
/// every pair found (most are met in several cells), which was most of the
/// overlap check's time on a large drawing.
class PairCollector {
 public:
  explicit PairCollector(std::size_t partner_count) : last_item_(partner_count, -1) {}

  void add(int item, int partner) {
    int& last_item = last_item_[static_cast<std::size_t>(partner)];
    if (last_item != item) {
      last_item = item;
      pairs_.emplace_back(item, partner);
    }
  }

  /// Order the partners of the item just collected; call once per item.
  void finish_item() {
    std::sort(pairs_.begin() + static_cast<std::ptrdiff_t>(item_begin_), pairs_.end());
    item_begin_ = pairs_.size();
  }

  [[nodiscard]] std::vector<std::pair<int, int>> take() { return std::move(pairs_); }

 private:
  std::vector<int> last_item_;  ///< Per partner, the last item paired with it.
  std::vector<std::pair<int, int>> pairs_;
  std::size_t item_begin_ = 0;
};

/// A counting pass over the cells is used only while the grid's bounding box
/// holds at most this many cells per entry; a sparser grid is sorted instead.
constexpr double max_cells_per_entry = 8.0;

}  // namespace

SpatialHash::SpatialHash(double cell_size) : cell_size_(cell_size) {}

void SpatialHash::insert(int item_index, const Aabb& aabb) {
  // spatial_hash.py:45-58.
  const auto fx0 = static_cast<CellCoord>(std::floor(aabb.min.x / cell_size_));
  const auto fx1 = static_cast<CellCoord>(std::floor(aabb.max.x / cell_size_));
  const auto fy0 = static_cast<CellCoord>(std::floor(aabb.min.y / cell_size_));
  const auto fy1 = static_cast<CellCoord>(std::floor(aabb.max.y / cell_size_));
  is_in_item_order_ = is_in_item_order_ && item_index >= last_item_;
  last_item_ = item_index;
  for (CellCoord cx = fx0; cx <= fx1; ++cx) {
    for (CellCoord cy = fy0; cy <= fy1; ++cy) {
      entries_.push_back(Entry{cx, cy, item_index});
      sorted_ = false;
    }
  }
}

void SpatialHash::insert_segment(int item_index, Vec2 p0, Vec2 p1, double pad) {
  // spatial_hash.py:60-97.
  const double length = std::hypot(p1.x - p0.x, p1.y - p0.y);
  if (length == 0.0) {
    insert(item_index, Aabb{Vec2{p0.x - pad, p0.y - pad}, Vec2{p0.x + pad, p0.y + pad}});
    return;
  }
  const long steps = std::max(1L, static_cast<long>(std::ceil(length / cell_size_)));
  const double dx = (p1.x - p0.x) / static_cast<double>(steps);
  const double dy = (p1.y - p0.y) / static_cast<double>(steps);
  for (long k = 0; k < steps; ++k) {
    const double px0 = p0.x + static_cast<double>(k) * dx;
    const double py0 = p0.y + static_cast<double>(k) * dy;
    const double px1 = px0 + dx;
    const double py1 = py0 + dy;
    const Aabb aabb{Vec2{std::min(px0, px1) - pad, std::min(py0, py1) - pad},
                    Vec2{std::max(px0, px1) + pad, std::max(py0, py1) + pad}};
    insert(item_index, aabb);
  }
}

std::optional<SpatialHash::CellBox> SpatialHash::compact_box() const {
  if (entries_.empty()) {
    return std::nullopt;
  }
  CellBox box{entries_[0].cx, entries_[0].cy, 0, 0};
  CellCoord max_x = box.min_x;
  CellCoord max_y = box.min_y;
  for (const Entry& entry : entries_) {
    box.min_x = std::min(box.min_x, entry.cx);
    box.min_y = std::min(box.min_y, entry.cy);
    max_x = std::max(max_x, entry.cx);
    max_y = std::max(max_y, entry.cy);
  }
  // In doubles: the product for far-apart cells would overflow an integer.
  const double height = static_cast<double>(max_y) - static_cast<double>(box.min_y) + 1.0;
  const double cells = (static_cast<double>(max_x) - static_cast<double>(box.min_x) + 1.0) * height;
  if (cells > max_cells_per_entry * static_cast<double>(entries_.size())) {
    return std::nullopt;
  }
  box.height = static_cast<std::size_t>(height);
  box.cells = static_cast<std::size_t>(cells);
  return box;
}

void SpatialHash::counting_sort(const CellBox& box) const {
  const auto cell_of = [&box](const Entry& entry) {
    return static_cast<std::size_t>(entry.cx - box.min_x) * box.height +
           static_cast<std::size_t>(entry.cy - box.min_y);
  };
  std::vector<std::size_t> next(box.cells + 1, 0);
  for (const Entry& entry : entries_) {
    ++next[cell_of(entry) + 1];
  }
  for (std::size_t cell = 1; cell < next.size(); ++cell) {
    next[cell] += next[cell - 1];
  }
  std::vector<Entry> ordered(entries_.size());
  for (const Entry& entry : entries_) {
    ordered[next[cell_of(entry)]++] = entry;
  }
  entries_.swap(ordered);
}

const std::vector<SpatialHash::Entry>& SpatialHash::sorted_entries() const {
  if (sorted_) {
    return entries_;
  }
  // A counting pass keeps the order entries came in, so it only yields
  // (cell, item) order when the items were inserted in ascending order.
  const std::optional<CellBox> box = is_in_item_order_ ? compact_box() : std::nullopt;
  if (box) {
    counting_sort(*box);
  } else {
    std::sort(entries_.begin(), entries_.end(), [](const Entry& lhs, const Entry& rhs) {
      return std::tie(lhs.cx, lhs.cy, lhs.item) < std::tie(rhs.cx, rhs.cy, rhs.item);
    });
  }
  sorted_ = true;
  return entries_;
}

std::size_t SpatialHash::item_count() const {
  int highest = -1;
  for (const Entry& entry : entries_) {
    highest = std::max(highest, entry.item);
  }
  return static_cast<std::size_t>(highest + 1);
}

SpatialHash::ItemSlots SpatialHash::slots_by_item() const {
  const std::vector<Entry>& entries = sorted_entries();
  ItemSlots slots;
  slots.begin.assign(item_count() + 1, 0);
  for (const Entry& entry : entries) {
    ++slots.begin[static_cast<std::size_t>(entry.item) + 1];
  }
  for (std::size_t item = 1; item < slots.begin.size(); ++item) {
    slots.begin[item] += slots.begin[item - 1];
  }
  slots.slot.resize(entries.size());
  std::vector<std::size_t> next(slots.begin.begin(), slots.begin.end() - 1);
  for (std::size_t slot = 0; slot < entries.size(); ++slot) {
    slots.slot[next[static_cast<std::size_t>(entries[slot].item)]++] = slot;
  }
  return slots;
}

std::vector<std::pair<int, int>> SpatialHash::candidate_pairs() const {
  // spatial_hash.py:99-113: every (i, j), i < j, sharing a cell, deduped
  // (Python uses a `set`). Entries are sorted by cell then item, so the
  // larger items of a cell follow an entry within its run.
  const std::vector<Entry>& entries = sorted_entries();
  const ItemSlots slots = slots_by_item();
  PairCollector collector(slots.begin.size() - 1);
  for (std::size_t item = 0; item + 1 < slots.begin.size(); ++item) {
    for (std::size_t at = slots.begin[item]; at < slots.begin[item + 1]; ++at) {
      const Entry& own = entries[slots.slot[at]];
      for (std::size_t next = slots.slot[at] + 1;
           next < entries.size() && same_cell(entries[next], own); ++next) {
        if (entries[next].item != own.item) {
          collector.add(own.item, entries[next].item);
        }
      }
    }
    collector.finish_item();
  }
  return collector.take();
}

std::vector<std::pair<int, int>> SpatialHash::candidate_pairs_with(const SpatialHash& other) const {
  const std::vector<Entry>& mine = sorted_entries();
  const std::vector<Entry>& theirs = other.sorted_entries();
  // Both are in cell order, so one forward sweep finds where each of my
  // entries' cell starts in theirs.
  std::vector<std::size_t> first_hit(mine.size());
  auto cursor = theirs.begin();
  for (std::size_t slot = 0; slot < mine.size(); ++slot) {
    cursor = std::lower_bound(cursor, theirs.end(), mine[slot], cell_before);
    first_hit[slot] = static_cast<std::size_t>(cursor - theirs.begin());
  }
  const ItemSlots slots = slots_by_item();
  PairCollector collector(other.item_count());
  for (std::size_t item = 0; item + 1 < slots.begin.size(); ++item) {
    for (std::size_t at = slots.begin[item]; at < slots.begin[item + 1]; ++at) {
      const Entry& own = mine[slots.slot[at]];
      for (std::size_t hit = first_hit[slots.slot[at]];
           hit < theirs.size() && same_cell(theirs[hit], own); ++hit) {
        collector.add(own.item, theirs[hit].item);
      }
    }
    collector.finish_item();
  }
  return collector.take();
}

}  // namespace rna_layout::overlap
