// Copyright (c) 2026 GeometryFactory (France)
//
// $URL$
// $Id$
// SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-Commercial
//
//
// Author(s)     : Andreas Fabri

#ifndef CGAL_INDEXED_CONSTRAINED_TRIANGULATION_PLUS_2_H
#define CGAL_INDEXED_CONSTRAINED_TRIANGULATION_PLUS_2_H

#include <CGAL/license/Indexed_triangulation_2.h>

#include <CGAL/Indexed_constrained_triangulation_2.h>

#include <algorithm>
#include <cstdint>
#include <iostream>
#include <limits>
#include <unordered_map>
#include <vector>

namespace CGAL {

/*!
\ingroup PkgIndexedTriangulation2Constraints
The identifier of a polyline constraint of a `Constraint_hierarchy`.
*/
struct Constraint_id
{
  /// The index of the constraint.
  std::uint32_t id = (std::numeric_limits<std::uint32_t>::max)();
  /// Whether it identifies a constraint.
  bool is_valid() const { return id != (std::numeric_limits<std::uint32_t>::max)(); }
  /// \cond SKIP_IN_MANUAL
  friend bool operator==(Constraint_id a, Constraint_id b) { return a.id == b.id; }
  friend bool operator!=(Constraint_id a, Constraint_id b) { return a.id != b.id; }
  friend bool operator<(Constraint_id a, Constraint_id b) { return a.id < b.id; }
  friend std::ostream& operator<<(std::ostream& os, Constraint_id c) { return os << 'c' << c.id; }
  /// \endcond
};

/*!
\ingroup PkgIndexedTriangulation2Variants

A constrained variant which keeps track of the input constraints: polylines,
identified by a `Constraint_id`, which may overlap and intersect. It is the
counterpart of `Constrained_triangulation_plus_2`.

Two consecutive vertices of a constraint form a *subconstraint*, which is a
constrained edge. Inserting a point in a constrained edge, or an intersection
point, inserts the new vertex in every constraint going through the edge.
A subconstraint can belong to several constraints (overlaps); its
*enclosing constraints* are the constraints going through it. Removing a
constraint removes the constraint flag of the edges that no other constraint
goes through.

The hierarchy is an observer: it derives from the constrained variant
`Base`, and only reacts to the events that the free functions send it
(`after_edge_split()`), so that every way of modifying the triangulation
keeps it up to date. Its state is made of indices and is copied with the
triangulation.

\tparam Base `Constrained_Delaunay_triangulation_variant<Itag, TDS>` (default)
        or `Constrained_triangulation_variant<Itag, TDS>`

\cgalModels{TriangulationVariant_2}
*/
template <class Base = Constrained_Delaunay_triangulation_variant<>>
class Constraint_hierarchy : public Base
{
  using V = typename Base::V;
  using F = typename Base::F;
  static constexpr std::uint32_t NIL = (std::numeric_limits<std::uint32_t>::max)();

  struct Node { V v; std::uint32_t prev = NIL, next = NIL; };
  struct Polyline { std::uint32_t first = NIL, last = NIL; bool alive = false; };
  struct Context { Constraint_id id; std::uint32_t node; };  // node: first vertex of the subconstraint

  static std::uint64_t key(V a, V b)
  {
    const std::uint64_t x = std::uint32_t(a), y = std::uint32_t(b);
    return (std::min)(x, y) << 32 | (std::max)(x, y);
  }

public:
  /// \cond SKIP_IN_MANUAL
  static constexpr bool has_hierarchy = true;

  template <class Tr>
  void initialize(Tr& tr)
  {
    Base::initialize(tr);
    nodes_.clear();
    polylines_.clear();
    contexts_.clear();
  }

  // --- events ---------------------------------------------------------------------

  // The constrained edge (a, b) was split by v: v is inserted in every
  // constraint going through (a, b).
  template <class Tr>
  void after_edge_split(V a, V b, V v, Tr& tr)
  {
    Base::after_edge_split(a, b, v, tr);
    const auto it = contexts_.find(key(a, b));
    if(it == contexts_.end()) return;
    const std::vector<Context> ctxs = std::move(it->second);
    contexts_.erase(it);
    for(const Context& c : ctxs) {
      const std::uint32_t n = c.node, m = nodes_[n].next;
      const std::uint32_t x = std::uint32_t(nodes_.size());
      nodes_.push_back(Node{ v, n, m });
      nodes_[n].next = x;
      nodes_[m].prev = x;
      contexts_[key(nodes_[n].v, v)].push_back({ c.id, n });
      contexts_[key(v, nodes_[m].v)].push_back({ c.id, x });
    }
  }

  // The vertex v, between the collinear subconstraints (a, v) and (v, b), is
  // removed: it is unlinked from every constraint going through it.
  template <class Tr>
  std::optional<std::pair<V, V>> before_removal(V v, Tr& tr)
  {
    const auto merge = Base::before_removal(v, tr);
    if(!merge) return merge;
    const V a = merge->first, b = merge->second;
    const auto it = contexts_.find(key(a, v));
    CGAL_assertion(it != contexts_.end());
    const std::vector<Context> cs = it->second;
    for(const Context& c : cs) {
      const std::uint32_t n = c.node;
      const std::uint32_t x = (nodes_[n].v == v) ? n : nodes_[n].next;
      const std::uint32_t p = nodes_[x].prev, q = nodes_[x].next;
      CGAL_precondition_msg(p != NIL && q != NIL, "the vertex is an endpoint of a constraint");
      nodes_[p].next = q;
      nodes_[q].prev = p;
      contexts_[key(a, b)].push_back({ c.id, p });
    }
    contexts_.erase(key(a, v));
    contexts_.erase(key(v, b));
    return merge;
  }

  // --- constraints -------------------------------------------------------------------

  Constraint_id new_constraint()
  {
    polylines_.push_back(Polyline{ NIL, NIL, true });
    return Constraint_id{ std::uint32_t(polylines_.size() - 1) };
  }

  // Appends v to the constraint; the last two vertices form a subconstraint.
  void append(Constraint_id cid, V v)
  {
    Polyline& pl = polylines_[cid.id];
    if(pl.last != NIL && nodes_[pl.last].v == v) return;
    const std::uint32_t x = std::uint32_t(nodes_.size());
    nodes_.push_back(Node{ v, pl.last, NIL });
    if(pl.last == NIL) pl.first = x;
    else {
      nodes_[pl.last].next = x;
      contexts_[key(nodes_[pl.last].v, v)].push_back({ cid, pl.last });
    }
    pl.last = x;
  }

  // Removes the constraint; returns the subconstraints no other constraint goes through.
  std::vector<std::pair<V, V>> remove(Constraint_id cid)
  {
    std::vector<std::pair<V, V>> freed;
    Polyline& pl = polylines_[cid.id];
    CGAL_precondition(pl.alive);
    for(std::uint32_t n = pl.first; n != NIL && nodes_[n].next != NIL; n = nodes_[n].next) {
      const V u = nodes_[n].v, w = nodes_[nodes_[n].next].v;
      auto it = contexts_.find(key(u, w));
      CGAL_assertion(it != contexts_.end());
      auto& cs = it->second;
      cs.erase(std::remove_if(cs.begin(), cs.end(), [&](const Context& c) { return c.id == cid && c.node == n; }),
               cs.end());
      if(cs.empty()) {
        contexts_.erase(it);
        freed.push_back({ u, w });
      }
    }
    pl.alive = false;
    return freed;
  }

  std::vector<V> vertices(Constraint_id cid) const
  {
    std::vector<V> res;
    for(std::uint32_t n = polylines_[cid.id].first; n != NIL; n = nodes_[n].next) res.push_back(nodes_[n].v);
    return res;
  }

  std::vector<Constraint_id> constraints() const
  {
    std::vector<Constraint_id> res;
    for(std::uint32_t i = 0; i < polylines_.size(); ++i)
      if(polylines_[i].alive) res.push_back(Constraint_id{ i });
    return res;
  }

  std::vector<Constraint_id> enclosing(V a, V b) const
  {
    std::vector<Constraint_id> res;
    const auto it = contexts_.find(key(a, b));
    if(it != contexts_.end()) for(const Context& c : it->second) res.push_back(c.id);
    return res;
  }

  std::vector<std::pair<V, V>> subconstraints() const
  {
    std::vector<std::pair<V, V>> res;
    for(const auto& [k, cs] : contexts_) {
      const Context& c = cs.front();
      res.push_back({ nodes_[c.node].v, nodes_[nodes_[c.node].next].v });
    }
    return res;
  }

  // The base checks, plus: each subconstraint is a constrained edge whose
  // contexts point to consecutive vertices of their constraint, and each
  // constrained edge is a subconstraint.
  template <class Tr>
  bool check_validity(const Tr& tr, bool verbose) const
  {
    if(!Base::check_validity(tr, verbose)) return false;
    auto fail = [&](const char* msg) {
      if(verbose) std::cerr << "Constraint_hierarchy: " << msg << "\n";
      return false;
    };
    for(const auto& [k, cs] : contexts_) {
      if(cs.empty()) return fail("empty context list");
      for(const Context& c : cs) {
        if(!polylines_[c.id.id].alive) return fail("context of a removed constraint");
        const std::uint32_t m = nodes_[c.node].next;
        if(m == NIL || key(nodes_[c.node].v, nodes_[m].v) != k) return fail("context not matching its constraint");
      }
      const auto& c = cs.front();
      const auto e = find_any_edge(nodes_[c.node].v, nodes_[nodes_[c.node].next].v, tr);
      if(!e || !is_constrained(e->first, e->second, tr)) return fail("subconstraint which is not a constrained edge");
    }
    for(auto [f, i] : constrained_edges(tr)) {
      const int d = dimension(tr);
      const V a = vertex(f, d == 1 ? 0 : ccw(i), tr), b = vertex(f, d == 1 ? 1 : cw(i), tr);
      if(contexts_.count(key(a, b)) == 0) return fail("constrained edge without constraint");
    }
    return true;
  }

  // the edge (a, b) in dimension 1 or 2
  template <class Tr>
  static std::optional<std::pair<F, int>> find_any_edge(V a, V b, const Tr& tr)
  {
    if(dimension(tr) == 2) return ITR_internal::find_edge(a, b, tr);
    if(dimension(tr) == 1)
      for(F f : faces(tr)) if(has_vertex(f, a, tr) && has_vertex(f, b, tr)) return std::make_pair(f, 2);
    return std::nullopt;
  }
  /// \endcond

private:
  std::vector<Node> nodes_;
  std::vector<Polyline> polylines_;
  std::unordered_map<std::uint64_t, std::vector<Context>> contexts_;
};

/*!
\ingroup PkgIndexedTriangulation2Classes
A constrained Delaunay triangulation which keeps track of its input
polyline constraints, the counterpart of
`Constrained_triangulation_plus_2<Constrained_Delaunay_triangulation_2>`.
*/
template <class GT, class Itag = No_constraint_intersection_requiring_constructions_tag,
          class TDS = Indexed_triangulation_data_structure_2>
using Indexed_constrained_Delaunay_triangulation_plus_2 =
  Indexed_triangulation_2<GT, TDS, Constraint_hierarchy<Constrained_Delaunay_triangulation_variant<Itag, TDS>>,
                          Plane_space>;

/// \cond SKIP_IN_MANUAL
#define CGAL_ITR_PLUS template <class GT, class TDS, class Base, class Space>
#define CGAL_TR_PLUS Indexed_triangulation_2<GT, TDS, Constraint_hierarchy<Base>, Space>
/// \endcond

/// \addtogroup PkgIndexedTriangulation2Constraints
/// @{

/*!
Inserts the constraint between the vertices `va` and `vb` and returns its id.
The constraint is split at the vertices on it and, depending on the
intersection tag, at its intersections with other constraints.
*/
CGAL_ITR_PLUS Constraint_id
insert_constraint(typename TDS_2_traits<TDS>::vertex_descriptor va,
                  typename TDS_2_traits<TDS>::vertex_descriptor vb, CGAL_TR_PLUS& tr)
{
  auto& h = tr.variant();
  const Constraint_id cid = h.new_constraint();
  h.append(cid, va);
  std::vector<typename TDS_2_traits<TDS>::vertex_descriptor> chain;
  ICT_internal::insert_segment(va, vb, tr, chain);
  for(auto w : chain) h.append(cid, w);
  return cid;
}

/// Inserts the points `p` and `q` and the constraint between them; returns its id.
CGAL_ITR_PLUS Constraint_id
insert_constraint(const typename CGAL_TR_PLUS::Point& p, const typename CGAL_TR_PLUS::Point& q, CGAL_TR_PLUS& tr)
{
  const auto va = insert(p, tr);
  const auto vb = insert(q, tr, face(va, tr));
  return insert_constraint(va, vb, tr);
}

/*!
Inserts the polyline through the points of `[first, last)` as one constraint,
closed if `closed` is `true`, and returns its id. Its segments may overlap or
intersect other constraints, and each other, as the intersection tag allows.
(`Constrained_triangulation_plus_2` names this function `insert_constraint()`.)
*/
template <class PointIterator, class GT, class TDS, class Base, class Space>
Constraint_id insert_polyline_constraint(PointIterator first, PointIterator last, CGAL_TR_PLUS& tr,
                                         bool closed = false)
{
  using V = typename TDS_2_traits<TDS>::vertex_descriptor;
  auto& h = tr.variant();
  const Constraint_id cid = h.new_constraint();
  if(first == last) return cid;

  const V v0 = insert(*first, tr);
  V prev = v0;
  h.append(cid, v0);
  auto add_segment = [&](V v) {
    if(v == prev) return;
    std::vector<V> chain;
    ICT_internal::insert_segment(prev, v, tr, chain);
    for(V w : chain) h.append(cid, w);
    prev = v;
  };
  for(++first; first != last; ++first)
    add_segment(insert(*first, tr, face(prev, tr)));
  if(closed) add_segment(v0);
  return cid;
}

/*!
Removes the constraint `cid`. The edges which no other constraint goes
through are no longer constrained; in a constrained Delaunay triangulation,
the constrained Delaunay property is restored around them. The vertices of
the constraint stay.
*/
CGAL_ITR_PLUS void remove_constraint(Constraint_id cid, CGAL_TR_PLUS& tr)
{
  using Tr = CGAL_TR_PLUS;
  const auto freed = tr.variant().remove(cid);
  for(auto [u, w] : freed) {
    const auto e = Constraint_hierarchy<Base>::find_any_edge(u, w, tr);
    CGAL_assertion(e.has_value());
    tr.variant().set_constrained(e->first, e->second, false, tr);
  }
  if constexpr(Base::is_Delaunay)
    if(dimension(tr) == 2)
      ICT_internal::restore_delaunay(std::vector<ICT_internal::Edge_vertices<Tr>>(freed.begin(), freed.end()), tr);
}

/// The ids of the constraints, in insertion order.
CGAL_ITR_PLUS std::vector<Constraint_id> constraints(const CGAL_TR_PLUS& tr)
{ return tr.variant().constraints(); }

/// The number of constraints.
CGAL_ITR_PLUS std::size_t number_of_constraints(const CGAL_TR_PLUS& tr)
{ return tr.variant().constraints().size(); }

/// The vertices of the constraint `cid`, in order: its input points, the
/// vertices lying on it, and its intersections with other constraints.
CGAL_ITR_PLUS std::vector<typename TDS_2_traits<TDS>::vertex_descriptor>
vertices_in_constraint(Constraint_id cid, const CGAL_TR_PLUS& tr)
{ return tr.variant().vertices(cid); }

/// The constraints going through the subconstraint `(va, vb)`, with
/// multiplicity (a closed or self-overlapping constraint may go through it several times).
CGAL_ITR_PLUS std::vector<Constraint_id>
enclosing_constraints(typename TDS_2_traits<TDS>::vertex_descriptor va,
                      typename TDS_2_traits<TDS>::vertex_descriptor vb, const CGAL_TR_PLUS& tr)
{ return tr.variant().enclosing(va, vb); }

/// The number of constraints going through the subconstraint `(va, vb)`.
CGAL_ITR_PLUS std::size_t
number_of_enclosing_constraints(typename TDS_2_traits<TDS>::vertex_descriptor va,
                                typename TDS_2_traits<TDS>::vertex_descriptor vb, const CGAL_TR_PLUS& tr)
{ return tr.variant().enclosing(va, vb).size(); }

/// The subconstraints, each one once, as pairs of vertices.
CGAL_ITR_PLUS std::vector<std::pair<typename TDS_2_traits<TDS>::vertex_descriptor,
                                    typename TDS_2_traits<TDS>::vertex_descriptor>>
subconstraints(const CGAL_TR_PLUS& tr)
{ return tr.variant().subconstraints(); }
/// @}

/// \cond SKIP_IN_MANUAL
#undef CGAL_ITR_PLUS
#undef CGAL_TR_PLUS
/// \endcond

} // namespace CGAL

#endif // CGAL_INDEXED_CONSTRAINED_TRIANGULATION_PLUS_2_H
