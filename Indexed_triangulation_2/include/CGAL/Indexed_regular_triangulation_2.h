// Copyright (c) 2026 GeometryFactory (France)
//
// $URL$
// $Id$
// SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-Commercial
//
//
// Author(s)     : Andreas Fabri

#ifndef CGAL_INDEXED_REGULAR_TRIANGULATION_2_H
#define CGAL_INDEXED_REGULAR_TRIANGULATION_2_H

#include <CGAL/license/Indexed_triangulation_2.h>

#include <CGAL/Indexed_triangulation_2.h>

#include <vector>

namespace CGAL {

/// \cond SKIP_IN_MANUAL
namespace ITR_internal {

// `perturbed_power_side()` below, in the degenerate case: kept apart, out of
// the way of the usual case.
template <class Tr, class P>
Oriented_side perturbed_power_side_degenerate(const Tr& tr, const P& p0, const P& p1, const P& p2, const P& p)
{
  const P* points[4] = { &p0, &p1, &p2, &p };
  std::sort(points, points + 4, [&tr](const P* a, const P* b) { return compare_xy(tr, *a, *b) == SMALLER; });
  // The leading monomials of the perturbed determinant, in this order: two
  // iterations suffice when p0, p1, p2 are positively oriented.
  for(int i = 3; i > 1; --i) {
    if(points[i] == &p)
      return ON_NEGATIVE_SIDE;
    Orientation o;
    if(points[i] == &p2 && (o = orientation(tr, p0, p1, p)) != COLLINEAR) return Oriented_side(o);
    if(points[i] == &p1 && (o = orientation(tr, p0, p, p2)) != COLLINEAR) return Oriented_side(o);
    if(points[i] == &p0 && (o = orientation(tr, p, p1, p2)) != COLLINEAR) return Oriented_side(o);
  }
  CGAL_assertion(false);
  return ON_NEGATIVE_SIDE;
}

// The power test of `p` against the power circle of `p0`, `p1`, `p2`, which
// are positively oriented, with the symbolic perturbation of
// `Regular_triangulation_2`: on a tie the answer is never
// ON_ORIENTED_BOUNDARY, so that the regular triangulation and the set of
// hidden points are unique, whatever the order of insertion. `os` is the
// result of the exact test, computed by the caller, as in
// `perturbed_side_of_oriented_circle()`.
template <class Tr, class P>
Oriented_side perturbed_power_side(Oriented_side os, const Tr& tr, const P& p0, const P& p1, const P& p2, const P& p)
{
  return os != ON_ORIENTED_BOUNDARY ? os : perturbed_power_side_degenerate(tr, p0, p1, p2, p);
}

} // namespace ITR_internal
/// \endcond

/*!
\ingroup PkgIndexedTriangulation2Variants

The variant of regular (weighted Delaunay) triangulations.

The vertices store weighted points. A weighted point whose lifted point is
above the lower hull of the lifted points does not appear in the
triangulation: it is *hidden*. A hidden vertex is a vertex of the data
structure without incident face (an isolated vertex), stored in the list of
the face which contains its point. Hidden vertices keep their index, so
vertex property maps (e.g. user data) work for them too; they are not vertices of the
graph \link PkgIndexedTriangulation2Graph `vertices(tr)`\endlink.

After an insertion, the repair performs 2-2 flips on the edges which are
not regular, and 3-1 flips which hide a vertex of degree 3. In dimension 1
the vertices which are not on the lower hull are hidden as well.

The variant stores three property maps: `"v:hidden_face"`, `"v:hidden_next"`
and `"f:hidden_head"`. Its data structure visitor redistributes the hidden
vertices among the faces created by every combinatorial operation.

Requires `GT` to be a model of `IndexedRegularTriangulationTraits_2`.

\tparam TDS the triangulation data structure

\cgalModels{TriangulationVariant_2}
*/
template <class TDS = Indexed_triangulation_data_structure_2>
class Regular_triangulation_variant : public Triangulation_variant_base
{
  using V = typename boost::graph_traits<TDS>::vertex_descriptor;
  using F = typename boost::graph_traits<TDS>::face_descriptor;

public:
  /// The vertices store weighted points.
  template <class GT> using Point = typename GT::Weighted_point_2;

  /// Some vertices can be hidden.
  static constexpr bool has_hidden_vertices = true;

  /// \cond SKIP_IN_MANUAL
  template <class Tr> void initialize(Tr& tr) { attach(tr); }

  template <class Tr>
  void attach(Tr& tr)
  {
    hidden_face_ = tr.tds().template add_property_map<V, F>("v:hidden_face").first;
    hidden_next_ = tr.tds().template add_property_map<V, V>("v:hidden_next").first;
    hidden_head_ = tr.tds().template add_property_map<F, V>("f:hidden_head").first;
  }

  template <class Tr> bool is_hidden(V v, const Tr&) const { return hidden_face_[v] != F(); }

  // The hidden lists are indices: renumbered with the elements.
  template <class Tr>
  void after_reorder(const std::vector<V>& new_vertex, const std::vector<F>& new_face, Tr& tr)
  {
    auto nv = [&](V v) { return v == V() ? v : new_vertex[v]; };
    auto nf = [&](F f) { return f == F() ? f : new_face[f]; };
    for(V v : tr.tds().vertices()) { hidden_face_[v] = nf(hidden_face_[v]); hidden_next_[v] = nv(hidden_next_[v]); }
    for(F f : tr.tds().faces()) hidden_head_[f] = nv(hidden_head_[f]);
  }

  // the face whose list contains the hidden vertex v
  F hiding_face(V v) const { return hidden_face_[v]; }

  std::vector<V> hidden_in(F f) const
  {
    std::vector<V> res;
    for(V h = hidden_head_[f]; h != V(); h = hidden_next_[h]) res.push_back(h);
    return res;
  }

  // --- the data structure visitor -------------------------------------------

  template <class Tr>
  struct Visitor : No_tds_visitor
  {
    Regular_triangulation_variant* var;
    const Tr* tr;

    void take(F f, std::vector<V>& out) { var->take_all(f, out); }
    void spread(const std::vector<V>& hs, std::initializer_list<F> fs) { var->distribute(hs, fs, *tr); }

    void after_insert_in_face(F f, F f1, F f2)
    { std::vector<V> h; take(f, h); spread(h, { f, f1, f2 }); }
    void after_insert_in_edge(F f, int, F n, int, F g, F hh)
    { std::vector<V> h; take(f, h); take(n, h); spread(h, { f, g, n, hh }); }
    void after_flip(F f, int, F n, int)
    { std::vector<V> h; take(f, h); take(n, h); spread(h, { f, n }); }
    void after_detach_degree_3(F f, int, F f1, int, F f2, int)
    { std::vector<V> h; take(f1, h); take(f2, h); for(V v : h) var->push(f, v); }
    void after_detach_vertex_1(F f, F g)
    { std::vector<V> h; take(g, h); for(V v : h) var->push(f, v); }
    void after_insert_in_edge_1(F f, F g)
    { std::vector<V> h; take(f, h); spread(h, { f, g }); }
  };

  template <class Tr>
  Visitor<Tr> make_visitor(Tr& tr) { return Visitor<Tr>{ {}, this, &tr }; }

  // --- insertion ----------------------------------------------------------------

  // Handles the cases where the new point is hidden, or replaces a vertex
  // with the same bare point and a smaller weight.
  template <class Tr>
  std::optional<std::pair<V, bool>>
  insert_special(const typename Tr::Point& p,
                 const Locate_result<F, typename Tr::Offset>& lr, Tr& tr, V existing)
  {
    auto& tds = tr.tds();
    const auto& gt = tr.geom_traits();
    const int dim = dimension(tds);

    switch(lr.type) {
    case Locate_type::VERTEX: {
      const V u = vertex(lr.face, lr.index, tds);
      const V v = (existing != V()) ? existing : tds.add_vertex();
      put(tr.point_map(), v, p);
      if(!(point(u, tr).weight() < p.weight())) {    // p is hidden by u
        push(finite_face_containing(u, tr), v);
        return std::make_pair(v, false);
      }
      // v replaces u in all its faces; u becomes hidden
      std::vector<F> fs;
      if(dim == 2) { for(F f : faces_around_vertex(u, tds)) fs.push_back(f); }
      else if(dim == 1) { const F f = face(u, tds); fs = { f, neighbor(f, 1 - index(f, u, tds), tds) }; }
      else fs = { face(u, tds) };
      for(F f : fs) tds.set_vertex(f, index(f, u, tds), v);
      tds.set_face(v, face(u, tds));
      tds.set_face(u, F());
      push(finite_face_containing(v, tr), u);
      return std::make_pair(v, true);
    }
    case Locate_type::FACE:
      if(power_side(lr.face, p, tr) == ON_POSITIVE_SIDE)
        return std::nullopt;
      break;
    case Locate_type::EDGE:
      if(dim == 2) {
        if(power_side(lr.face, p, tr) == ON_POSITIVE_SIDE)
          return std::nullopt;
      } else if(gt.power_side_of_bounded_power_circle_2_object()(
                  point(vertex(lr.face, 0, tds), tr), point(vertex(lr.face, 1, tds), tr), p) == ON_BOUNDED_SIDE)
        return std::nullopt;
      break;
    default:
      return std::nullopt;   // outside the convex hull: never hidden
    }

    const V v = (existing != V()) ? existing : tds.add_vertex();
    put(tr.point_map(), v, p);
    push(lr.face, v);
    return std::make_pair(v, false);
  }

  // --- removal --------------------------------------------------------------------

  // The hidden vertices of the faces of v, taken out of their lists: they are
  // inserted again after the removal.
  template <class Tr>
  std::vector<V> extract_hidden_around(V v, Tr& tr)
  {
    const auto& tds = tr.tds();
    std::vector<V> res;
    std::vector<F> fs;
    switch(dimension(tds)) {
    case 2: for(F f : faces_around_vertex(v, tds)) fs.push_back(f); break;
    case 1: { const F f = face(v, tds); fs = { f, neighbor(f, 1 - index(f, v, tds), tds) }; break; }
    default: fs = { face(v, tds) };
    }
    for(F f : fs) take_all(f, res);
    for(V h : res) hidden_face_[h] = F();
    return res;
  }

  template <class Tr>
  void remove_hidden(V v, Tr&)
  {
    const F f = hidden_face_[v];
    if(hidden_head_[f] == v) hidden_head_[f] = hidden_next_[v];
    else {
      V h = hidden_head_[f];
      while(hidden_next_[h] != v) h = hidden_next_[h];
      hidden_next_[h] = hidden_next_[v];
    }
    hidden_face_[v] = F();
    hidden_next_[v] = V();
  }

  // the perturbed power test of `p` against the finite face `f`
  template <class Tr>
  static Oriented_side power_side(F f, const typename Tr::Point& p, const Tr& tr)
  {
    const auto& a = point(f, 0, tr); const auto& b = point(f, 1, tr); const auto& c = point(f, 2, tr);
    const Oriented_side os = tr.geom_traits().power_side_of_oriented_power_circle_2_object()(a, b, c, p);
    return ITR_internal::perturbed_power_side(os, tr, a, b, c, p);
  }

  // an ear is regular if no other vertex of the hole is below its lifted plane
  template <class Tr>
  bool ear_conflict(const typename Tr::Point& p, const typename Tr::Point& w, const typename Tr::Point& q,
                    const typename Tr::Point& x, const Tr& tr) const
  {
    const Oriented_side os = tr.geom_traits().power_side_of_oriented_power_circle_2_object()(p, w, q, x);
    return ITR_internal::perturbed_power_side(os, tr, p, w, q, x) == ON_POSITIVE_SIDE;
  }

  template <class Tr>
  std::vector<V> extract_for_rebuild(Tr& tr)
  {
    std::vector<V> res;
    for(F f : faces(tr.tds())) take_all(f, res);
    return res;
  }

  template <class Tr>
  void restore_after_rebuild(Tr& tr, const std::vector<V>& hs)
  {
    for(V h : hs) {
      F target;
      for(F f : faces(tr.tds()))
        if(!is_infinite(f, tr) && contains(f, h, tr)) { target = f; break; }
      CGAL_assertion(target != F());
      push(target, h);
    }
  }

  // Dimension 1: hides the neighbors of v which are no longer on the lower hull.
  template <class Tr>
  void after_insertion(V v, Tr& tr)
  {
    auto& tds = tr.tds();
    if(dimension(tds) != 1) return;
    auto vis = ITR_internal::make_visitor(tr);
    const F f0 = face(v, tds);
    F edges[2] = { f0, neighbor(f0, 1 - index(f0, v, tds), tds) };
    for(F e : edges) {
      for(;;) {
        const int kv = index(e, v, tds);
        const V u = vertex(e, 1 - kv, tds);
        if(is_infinite(u, tr)) break;
        const F e2 = neighbor(e, kv, tds);            // the other edge of u
        const V w = vertex(e2, 1 - index(e2, u, tds), tds);
        if(is_infinite(w, tr)) break;
        if(tr.geom_traits().power_side_of_bounded_power_circle_2_object()(
             point(v, tr), point(w, tr), point(u, tr)) == ON_BOUNDED_SIDE)
          break;                                        // u stays on the lower hull
        e = detach_vertex_1(u, tds, vis);
        push(e, u);
      }
    }
  }

  // Edge (f, i) opposite to the new vertex, between two finite faces.
  template <class Tr>
  Repair_action repair_action(F f, int i, const Tr& tr) const
  {
    if(power_side(f, point_across(f, i, tr), tr) != ON_POSITIVE_SIDE)
      return Repair_action::KEEP;

    // the quadrilateral (v, x, c, y) is convex iff it turns left at x and y
    const auto& v = point(f, i, tr);
    const auto& x = point(f, ccw(i), tr);
    const auto& y = point(f, cw(i), tr);
    const auto& c = point_across(f, i, tr);
    const Orientation ox = ITR_internal::orientation(tr, v, x, c);
    const Orientation oy = ITR_internal::orientation(tr, c, y, v);
    if(ox == LEFT_TURN && oy == LEFT_TURN) return Repair_action::FLIP;
    // a reflex vertex of degree 3 is hidden (3-1 flip); a vertex of degree 4
    // lying on the segment (v, c) too (4-2 flip)
    const std::size_t dx = degree(vertex(f, ccw(i), tr.tds()), tr.tds());
    const std::size_t dy = degree(vertex(f, cw(i), tr.tds()), tr.tds());
    if(ox != LEFT_TURN && (dx == 3 || (ox == COLLINEAR && dx == 4))) return Repair_action::HIDE_CCW;
    if(oy != LEFT_TURN && (dy == 3 || (oy == COLLINEAR && dy == 4))) return Repair_action::HIDE_CW;
    return Repair_action::POSTPONE;   // becomes flippable after other flips
  }

  // Hides x, of degree 3 (3-1 flip), or of degree 4 between two collinear
  // neighbors (4-2 flip: one flip brings it to degree 3, with a transient
  // flat face, then the 3-1 flip).
  template <class Tr, class Visitor_>
  F hide_vertex(V x, Tr& tr, Visitor_& vis)
  {
    auto& tds = tr.tds();
    if(degree(x, tds) == 4) {
      std::vector<V> nb;
      for(V w : vertices_around_vertex(x, tds)) nb.push_back(w);
      // the collinear pair is finite; flip the edge to a vertex of the other pair
      const bool pair02 = !is_infinite(nb[0], tr) && !is_infinite(nb[2], tr) &&
        ITR_internal::orientation(tr, point(nb[0], tr), point(x, tr), point(nb[2], tr)) == COLLINEAR;
      // flip toward the infinite vertex if it is in the other pair, so that
      // the 3-1 flip merges the finite faces
      const V p1 = pair02 ? nb[1] : nb[0], p2 = pair02 ? nb[3] : nb[2];
      const V p = is_infinite(p2, tr) ? p2 : p1;
      const auto e = ITR_internal::find_edge(x, p, tr);
      CGAL_assertion(e.has_value());
      flip(e->first, e->second, tds, vis);
    }
    const F g = detach_degree_3(x, tds, vis);
    push(g, x);
    return g;
  }

  // Hidden vertices: isolated, in the list of their face, inside it.
  template <class Tr>
  bool check_validity(const Tr& tr, bool verbose) const
  {
    const auto& tds = tr.tds();
    auto fail = [&](const char* msg, auto e) {
      if(verbose) std::cerr << "Regular_triangulation_variant: " << msg << " (" << e << ")\n";
      return false;
    };
    std::size_t in_lists = 0, hidden = 0;
    for(F f : faces(tds))
      for(V h : hidden_in(f)) {
        ++in_lists;
        if(hidden_face_[h] != f) return fail("hidden vertex in the list of another face", h);
        if(!contains(f, h, tr)) return fail("hidden vertex outside its face", h);
      }
    for(V v : vertices(tds))
      if(is_hidden(v, tr)) {
        ++hidden;
        if(face(v, tds) != F()) return fail("hidden vertex with an incident face", v);
        if(tds.is_removed(hidden_face_[v])) return fail("hidden vertex in a removed face", v);
      }
    return in_lists == hidden || fail("hidden vertices missing from the lists", hidden - in_lists);
  }

  // --- lists ----------------------------------------------------------------------

  void push(F f, V v)
  {
    hidden_next_[v] = hidden_head_[f];
    hidden_head_[f] = v;
    hidden_face_[v] = f;
  }

  void take_all(F f, std::vector<V>& out)
  {
    for(V h = hidden_head_[f]; h != V(); ) {
      const V next = hidden_next_[h];
      out.push_back(h);
      hidden_next_[h] = V();
      h = next;
    }
    hidden_head_[f] = V();
  }

  // Assigns each hidden vertex to a finite face among `fs` which contains it.
  template <class Tr>
  void distribute(const std::vector<V>& hs, std::initializer_list<F> fs, const Tr& tr)
  {
    for(V h : hs) {
      F target;
      for(F f : fs)
        if(!is_infinite(f, tr) && contains(f, h, tr)) { target = f; break; }
      if(target == F())   // inexact predicates only: keep it in a finite face
        for(F f : fs) if(!is_infinite(f, tr)) { target = f; break; }
      push(target, h);
    }
  }

  // Whether the closed face (edge in dimension 1) f contains the bare point of h.
  template <class Tr>
  bool contains(F f, V h, const Tr& tr) const
  {
    const auto& tds = tr.tds();
    const auto& p = point(h, tr);
    switch(dimension(tds)) {
    case 2:
      for(int i = 0; i < 3; ++i)
        if(ITR_internal::orientation(tr, point(f, ccw(i), tr), point(f, cw(i), tr), p) == RIGHT_TURN)
          return false;
      return true;
    case 1: {
      const auto& a = point(vertex(f, 0, tds), tr);
      const auto& b = point(vertex(f, 1, tds), tr);
      return ITR_internal::compare_xy(tr, a, p) != ITR_internal::compare_xy(tr, b, p)
             || ITR_internal::equal(tr, a, p) || ITR_internal::equal(tr, b, p);
    }
    default:
      return ITR_internal::equal(tr, point(vertex(f, 0, tds), tr), p);
    }
  }

  // A finite face (edge in dimension 1) incident to the visible vertex u.
  template <class Tr>
  F finite_face_containing(V u, const Tr& tr) const
  {
    const auto& tds = tr.tds();
    const F f = face(u, tds);
    if(dimension(tds) == 2) {
      for(F g : faces_around_vertex(u, tds)) if(!is_infinite(g, tr)) return g;
    } else if(dimension(tds) == 1) {
      if(!is_infinite(f, tr)) return f;
      return neighbor(f, 1 - index(f, u, tds), tds);
    }
    return f;
  }
  /// \endcond

private:
  typename TDS::template Property_map<V, F> hidden_face_;
  typename TDS::template Property_map<V, V> hidden_next_;
  typename TDS::template Property_map<F, V> hidden_head_;
};

/*!
\ingroup PkgIndexedTriangulation2Classes
The regular triangulation of weighted points in the plane.
*/
template <class GT, class TDS = Indexed_triangulation_data_structure_2>
using Indexed_regular_triangulation_2 =
  Indexed_triangulation_2<GT, TDS, Regular_triangulation_variant<TDS>, Plane_space>;

/// \addtogroup PkgIndexedTriangulation2Access
/// @{

/// The hidden vertices of a regular triangulation.
template <class Tr>
auto hidden_vertices(const Tr& tr)
{
  struct Is_hidden {
    const Tr* tr = nullptr;
    bool operator()(typename boost::graph_traits<Tr>::vertex_descriptor v) const { return tr->variant().is_hidden(v, *tr); }
  };
  const auto all = vertices(tr.tds());
  return make_range(boost::make_filter_iterator(Is_hidden{ &tr }, all.begin(), all.end()),
                    boost::make_filter_iterator(Is_hidden{ &tr }, all.end(), all.end()));
}

/// The hidden vertices whose points are in the face `f`.
template <class Tr>
std::vector<typename boost::graph_traits<Tr>::vertex_descriptor>
hidden_vertices(typename boost::graph_traits<Tr>::face_descriptor f,
                const Tr& tr)
{ return tr.variant().hidden_in(f); }

/// The face in whose list the hidden vertex `v` is.
/// \pre \link PkgIndexedTriangulation2Access `is_hidden(v, tr)`\endlink
template <class Tr>
typename boost::graph_traits<Tr>::face_descriptor
hiding_face(typename boost::graph_traits<Tr>::vertex_descriptor v,
            const Tr& tr)
{ return tr.variant().hiding_face(v); }
/// @}

/// \addtogroup PkgIndexedTriangulation2Validity
/// @{

/*!
Checks that the triangulation is regular: every edge between two finite
faces is locally regular, every vertex of a 1-dimensional triangulation is
on the lower hull, and no hidden vertex is above the lower hull. Together
with \link PkgIndexedTriangulation2Validity `is_valid()`\endlink, this implies that the triangulation is the regular
triangulation of all its points.
*/
template <class Tr>
bool is_regular(const Tr& tr,
                bool verbose = false)
{
  const auto& tds = tr.tds();
  const auto& gt = tr.geom_traits();
  auto fail = [&](const char* msg, auto e) {
    if(verbose) std::cerr << "is_regular(): " << msg << " (" << e << ")\n";
    return false;
  };

  if(dimension(tds) == 2) {
    for(auto f : faces(tr)) {
      for(int i = 0; i < 3; ++i) {
        if(is_infinite(neighbor(f, i, tr), tr)) continue;
        if(gt.power_side_of_oriented_power_circle_2_object()(
             point(f, 0, tr), point(f, 1, tr), point(f, 2, tr), point_across(f, i, tr)) == ON_POSITIVE_SIDE)
          return fail("edge not locally regular", f);
      }
      for(auto h : hidden_vertices(f, tr))
        if(gt.power_side_of_oriented_power_circle_2_object()(
             point(f, 0, tr), point(f, 1, tr), point(f, 2, tr), point(h, tr)) == ON_POSITIVE_SIDE)
          return fail("hidden vertex below the lower hull", h);
    }
  }
  if(dimension(tds) == 1) {
    for(auto f : faces(tds)) {
      if(is_infinite(f, tr)) continue;
      const auto& a = point(vertex(f, 0, tr), tr);
      const auto& b = point(vertex(f, 1, tr), tr);
      for(int k = 0; k < 2; ++k) {          // the vertex beyond each end
        const auto n = neighbor(f, 1 - k, tr);
        const auto w = mirror_vertex(f, 1 - k, tr);
        CGAL_USE(n);
        if(is_infinite(w, tr)) continue;
        const auto& u = point(vertex(f, k, tr), tr);
        if(gt.power_side_of_bounded_power_circle_2_object()(k == 0 ? b : a, point(w, tr), u) != ON_BOUNDED_SIDE)
          return fail("vertex not on the lower hull", vertex(f, k, tr));
      }
      for(auto h : hidden_vertices(f, tr))
        if(gt.power_side_of_bounded_power_circle_2_object()(a, b, point(h, tr)) == ON_BOUNDED_SIDE)
          return fail("hidden vertex below the lower hull", h);
    }
  }
  return true;
}
/// @}

} // namespace CGAL

#endif // CGAL_INDEXED_REGULAR_TRIANGULATION_2_H
