// Copyright (c) 2026 GeometryFactory (France)
//
// $URL$
// $Id$
// SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-Commercial
//
//
// Author(s)     : Andreas Fabri

#ifndef CGAL_INDEXED_PERIODIC_TRIANGULATION_2_H
#define CGAL_INDEXED_PERIODIC_TRIANGULATION_2_H

#include <CGAL/license/Indexed_triangulation_2.h>

#include <CGAL/Indexed_triangulation_2.h>

#include <array>
#include <map>
#include <tuple>

namespace CGAL {

/*!
\ingroup PkgIndexedTriangulation2Spaces
The offset of a point in a frame of the flat torus: the number of periods to
translate it by, in x and y.
*/
struct Torus_offset
{
  int x = 0; ///< periods in x
  int y = 0; ///< periods in y
  /// \cond SKIP_IN_MANUAL
  friend Torus_offset operator+(Torus_offset a, Torus_offset b) { return { a.x + b.x, a.y + b.y }; }
  friend Torus_offset operator-(Torus_offset a, Torus_offset b) { return { a.x - b.x, a.y - b.y }; }
  friend bool operator==(Torus_offset a, Torus_offset b) { return a.x == b.x && a.y == b.y; }
  friend bool operator!=(Torus_offset a, Torus_offset b) { return !(a == b); }
  friend bool operator<(Torus_offset a, Torus_offset b) { return std::tie(a.x, a.y) < std::tie(b.x, b.y); }
  friend std::ostream& operator<<(std::ostream& os, Torus_offset o) { return os << '(' << o.x << ',' << o.y << ')'; }
  /// \endcond
};

/*!
\ingroup PkgIndexedTriangulation2Spaces

The flat torus \f$ [x_{min}, x_{min} + c) \times [y_{min}, y_{min} + c) \f$,
with period \f$ c \f$.

- There is no infinite vertex: every vertex and face is finite, and the data
  structure is a torus (Euler characteristic 0).
- The points are stored in the domain. Each face *position* stores an
  integer offset, in the face property `"f:offsets"` (of type
  `std::array<Torus_offset, 3>`): the point of the vertex `i` of `f`, in the
  frame of `f`, is `point(vertex(f, i)) + offsets[f][i] * c`. Different faces
  may use different frames; the frame change between two adjacent faces is
  read on a shared vertex.
- The offsets follow the combinatorial operations through the data structure
  visitor of the space: \link PkgIndexedTriangulation2TDSOperations `insert_in_face()`\endlink, \link PkgIndexedTriangulation2TDSOperations `insert_in_edge()`\endlink and \link PkgIndexedTriangulation2TDSOperations `flip()`\endlink
  are the operations of the data structure, not copies.
- The triangulation starts with a \f$ k \times k \f$ grid of dummy points
  (\f$ k \geq 3 \f$, 4 by default), whose Delaunay triangulation in the
  1-sheeted covering is a simplicial complex: the largest empty disk has
  diameter \f$ \sqrt{2} c / k < c / 2 \f$, and insertions only shrink the
  empty disks, so Delaunay triangulations stay simplicial complexes. This
  replaces the 9-sheeted covering of `Periodic_2_triangulation_2`, at the
  price of the dummy vertices, which vertex removal will remove.

\link PkgIndexedTriangulation2Access `point(f, i, tr)`\endlink constructs translated points. With a kernel whose
constructions are not exact, the predicates should instead take (point,
offset) pairs, as the traits of `Periodic_2_triangulation_2` do: only
`point_in_face()`, \link PkgIndexedTriangulation2Access `point_across()`\endlink and `translate()` would change. With
double coordinates, points whose coordinates are multiples of a power of 2
dividing the period are translated exactly.

Weighted points are not supported.

\tparam FT the number type of the coordinates
\tparam TDS the triangulation data structure

\cgalModels{TriangulationSpace_2}
*/

template <class FT, class TDS = Indexed_triangulation_data_structure_2>
class Flat_torus_space
{
public:
  /// The offset type.
  using Offset = Torus_offset;
  /// \cond SKIP_IN_MANUAL
  using F = typename boost::graph_traits<TDS>::face_descriptor;
  using V = typename boost::graph_traits<TDS>::vertex_descriptor;
  using Offsets = std::array<Offset, 3>;
  using Offset_map = typename TDS::template Property_map<F, Offsets>;
  /// \endcond
  /// No infinite vertex.
  static constexpr bool has_infinite_vertex = false;

  /// The torus of the domain \f$ [x_{min}, x_{min} + c) \times [y_{min}, y_{min} + c) \f$,
  /// started with a `dummy_grid` \f$ \times \f$ `dummy_grid` grid of dummy points.
  explicit Flat_torus_space(FT xmin = FT(0), FT ymin = FT(0), FT period = FT(1), int dummy_grid = 4)
    : xmin_(xmin), ymin_(ymin), c_(period), k_(dummy_grid)
  { CGAL_precondition(dummy_grid >= 3); }

  /// The period.
  FT period() const { return c_; }
  /// The property map of the offsets of the face positions.
  Offset_map offset_map() const { return om_; }
  /// \cond SKIP_IN_MANUAL
  int euler_characteristic() const { return 0; }

  // --- data -------------------------------------------------------------------

  template <class Tr>
  void attach(Tr& tr)
  { om_ = tr.tds().template add_property_map<F, Offsets>("f:offsets").first; }

  // The k x k grid, two triangles per cell, offsets wrapping around.
  template <class Tr>
  void initialize(Tr& tr)
  {
    using Point = typename Tr::Point;
    auto& tds = tr.tds();
    CGAL_precondition(tds.number_of_vertices() == 0);
    attach(tr);

    std::vector<V> grid(std::size_t(k_) * k_);
    for(int i = 0; i < k_; ++i)
      for(int j = 0; j < k_; ++j) {
        const V v = tds.add_vertex();
        put(tr.point_map(), v, Point(xmin_ + c_ * FT(i) / FT(k_), ymin_ + c_ * FT(j) / FT(k_)));
        grid[std::size_t(i) * k_ + j] = v;
      }

    auto at = [&](int i, int j) { return std::make_pair(grid[std::size_t(i % k_) * k_ + j % k_],
                                                        Offset{ i / k_, j / k_ }); };

    std::vector<F> fs;
    auto add = [&](std::pair<V, Offset> a, std::pair<V, Offset> b, std::pair<V, Offset> c) {
      const F f = tds.add_face(a.first, b.first, c.first);
      om_[f] = { a.second, b.second, c.second };
      fs.push_back(f);
    };
    for(int i = 0; i < k_; ++i)
      for(int j = 0; j < k_; ++j) {
        add(at(i, j), at(i + 1, j), at(i + 1, j + 1));
        add(at(i, j), at(i + 1, j + 1), at(i, j + 1));
      }

    // adjacency: the directed edge a->b with offset difference d is glued to b->a with -d
    std::map<std::tuple<std::size_t, std::size_t, Offset>, std::pair<F, int>> edges;
    auto key = [&](F f, int j, bool twin) {
      const int a = twin ? cw(j) : ccw(j), b = twin ? ccw(j) : cw(j);
      return std::make_tuple(std::size_t(vertex(f, a, tds)), std::size_t(vertex(f, b, tds)),
                             om_[f][b] - om_[f][a]);
    };
    for(F f : fs) for(int j = 0; j < 3; ++j) edges[key(f, j, false)] = { f, j };
    for(F f : fs)
      for(int j = 0; j < 3; ++j) {
        const auto it = edges.find(key(f, j, true));
        CGAL_assertion(it != edges.end());
        tds.set_neighbor(f, j, it->second.first);
      }
    for(F f : fs) for(int j = 0; j < 3; ++j) tds.set_face(vertex(f, j, tds), f);
    tds.set_dimension(2);
    tds.update_opposite_indices();
  }

  // --- elements ---------------------------------------------------------------

  template <class Tr> bool is_infinite_vertex(V, const Tr&) const { return false; }
  template <class Tr> bool is_infinite_face(F, const Tr&) const { return false; }

  template <class Tr>
  Iterator_range<typename Tr::All_vertices_iterator> finite_vertex_range(const Tr& tr) const
  { return vertices(tr.tds()); }

  template <class Tr>
  std::size_t count_finite_vertices(const Tr& tr) const { return tr.tds().number_of_vertices(); }

  template <class Tr>
  std::size_t count_finite_faces(const Tr& tr) const { return tr.tds().number_of_faces(); }

  // --- frames -----------------------------------------------------------------

  template <class Tr>
  typename Tr::Point translate(const typename Tr::Point& p, Offset o, const Tr&) const
  {
    static_assert(std::is_same_v<typename Tr::Point, typename Tr::Geom_traits::Point_2>,
                  "Flat_torus_space: weighted points are not supported");
    return typename Tr::Point(p.x() + c_ * FT(o.x), p.y() + c_ * FT(o.y));
  }

  template <class Tr>
  typename Tr::Point point_in_face(F f, int i, const Tr& tr) const
  { return translate(point(vertex(f, i, tr.tds()), tr), om_[f][i], tr); }

  // The mirror vertex c of (f, i) in the frame of f, through the shared
  // vertex x = vertex(f, ccw(i)) = vertex(n, cw(mi)).
  template <class Tr>
  typename Tr::Point point_across(F f, int i, const Tr& tr) const
  {
    const auto& tds = tr.tds();
    const F n = neighbor(f, i, tds);
    const int mi = mirror_index(f, i, tds);
    return translate(point(vertex(n, mi, tds), tr), om_[n][mi] + om_[f][ccw(i)] - om_[n][cw(mi)], tr);
  }

  // A point in the frame `off` of f is in the frame `result` of neighbor(f, i).
  template <class Tr>
  Offset offset_to_neighbor(Offset off, F f, int i, const Tr& tr) const
  {
    const auto& tds = tr.tds();
    const F n = neighbor(f, i, tds);
    const int mi = mirror_index(f, i, tds);
    return off + om_[n][cw(mi)] - om_[f][ccw(i)];
  }

  // --- offsets through the TDS operations ----------------------------------------
  //
  // The positions moved by each operation are documented with No_tds_visitor.

  struct Visitor : No_tds_visitor
  {
    Offset_map om;
    Offset new_vertex;   // offset of the new vertex in the frame of the split face

    void after_insert_in_face(F f, F f1, F f2)
    {
      const Offsets o = om[f];
      om[f1] = { o[0], new_vertex, o[2] };
      om[f2] = { o[0], o[1], new_vertex };
      om[f][0] = new_vertex;
    }

    // The new vertex is given in f's frame; in n's frame through a.
    void after_insert_in_edge(F f, int i, F n, int ni, F g, F h)
    {
      const Offsets of = om[f], on = om[n];
      const Offset nv_n = new_vertex + on[cw(ni)] - of[ccw(i)];
      om[g] = { of[i], new_vertex, of[cw(i)] };
      om[h] = { on[ni], nv_n, on[cw(ni)] };
      om[f][cw(i)] = new_vertex;
      om[n][cw(ni)] = nv_n;
    }

    // c moves into f, expressed in f's frame through x; v moves into n
    // through y (x and y are still at their old positions in both faces).
    void after_flip(F f, int i, F n, int ni)
    {
      const Offsets of = om[f], on = om[n];
      om[f][cw(i)]  = on[ni] + of[ccw(i)] - on[cw(ni)];
      om[n][cw(ni)] = of[i] + on[ccw(ni)] - of[cw(i)];
    }

    void after_reorient(F f) { std::swap(om[f][0], om[f][1]); }
    void after_copy_face(F g, F f) { om[g] = om[f]; }
  };

  template <class Tr>
  Visitor make_visitor(Tr&, Offset new_vertex = Offset()) const { return Visitor{ {}, om_, new_vertex }; }

  // --- location and insertion -----------------------------------------------------

  template <class Tr>
  Locate_result<F, Offset> locate_point(const typename Tr::Point& p, const Tr& tr, F hint) const
  {
    const auto& tds = tr.tds();
    CGAL_precondition(xmin_ <= p.x() && p.x() < xmin_ + c_ && ymin_ <= p.y() && p.y() < ymin_ + c_);
    const F start = (hint != F() && tds.has_valid_index(hint) && !tds.is_removed(hint))
                      ? hint : *faces(tds).begin();
    return ITR_internal::locate_in_dimension_2(p, tr, start, Offset());
  }

  template <class Tr, class Visitor>
  V insert_outside(const typename Tr::Point&, const Locate_result<F, Offset>&, Tr&, Visitor&, V = V()) const
  {
    CGAL_assertion(false);   // the torus has no outside
    return V();
  }

  template <class Tr> bool must_flip(F, int, const Tr&) const { return false; }
  template <class Tr> bool can_flip(F, int, const Tr&) const { return true; }

  // Both vertices of an edge must give the same frame change across it.
  template <class Tr>
  bool check_validity(const Tr& tr, bool verbose) const
  {
    const auto& tds = tr.tds();
    for(F f : faces(tds))
      for(int i = 0; i < 3; ++i) {
        const F n = neighbor(f, i, tds);
        const int mi = mirror_index(f, i, tds);
        if(om_[n][cw(mi)] - om_[f][ccw(i)] != om_[n][ccw(mi)] - om_[f][cw(i)]) {
          if(verbose) std::cerr << "Flat_torus_space: inconsistent offsets across (" << f << ", " << i << ")\n";
          return false;
        }
      }
    return true;
  }

  /// \endcond

private:
  FT xmin_, ymin_, c_;
  int k_;
  Offset_map om_;
};

/*!
\ingroup PkgIndexedTriangulation2Classes
A triangulation of points of the flat torus, without flip criterion.
*/
template <class GT, class TDS = Indexed_triangulation_data_structure_2>
using Indexed_periodic_triangulation_2 =
  Indexed_triangulation_2<GT, TDS, Basic_triangulation_variant, Flat_torus_space<typename GT::FT, TDS>>;

/*!
\ingroup PkgIndexedTriangulation2Classes
The Delaunay triangulation of points of the flat torus. Construct it with the
domain: `Indexed_periodic_Delaunay_triangulation_2<GT> pdt(GT(), Flat_torus_space<GT::FT>(xmin, ymin, period));`
*/
template <class GT, class TDS = Indexed_triangulation_data_structure_2>
using Indexed_periodic_Delaunay_triangulation_2 =
  Indexed_triangulation_2<GT, TDS, Delaunay_triangulation_variant, Flat_torus_space<typename GT::FT, TDS>>;

} // namespace CGAL

#endif // CGAL_INDEXED_PERIODIC_TRIANGULATION_2_H
