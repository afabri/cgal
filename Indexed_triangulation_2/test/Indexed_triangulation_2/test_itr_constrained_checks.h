#ifndef CGAL_TEST_ITR_CONSTRAINED_CHECKS_H
#define CGAL_TEST_ITR_CONSTRAINED_CHECKS_H

#include <CGAL/Indexed_constrained_triangulation_2.h>
#include "test_itr_utilities.h"

#include <algorithm>
#include <vector>

namespace test_itr {

// Brute-force check of a constrained triangulation against the input segments:
// - every segment is a chain of constrained edges through the vertices on it;
// - no other edge is constrained;
// - if `delaunay`, the global constrained Delaunay property: a vertex inside
//   the circumcircle of a face is not visible from the face (the segment from
//   the centroid of the face to the vertex is blocked by a segment).
// The centroid test works on coordinates scaled by 3, so that it is exact for
// integer coordinates with Exact_predicates_inexact_constructions_kernel.
template <class T, class P>
void check_constrained(const T& tr, const std::vector<Seg<P>>& segs, bool delaunay)
{
  CHECK(is_valid(tr, true));
  if(delaunay) CHECK(is_delaunay(tr, true));
  const int d = dimension(tr);

  for(const Seg<P>& s : segs) {
    std::vector<typename T::vertex_descriptor> on;
    for(auto v : finite_vertices(tr)) if(on_segment(s.first, s.second, point(v, tr))) on.push_back(v);
    std::sort(on.begin(), on.end(), [&](auto a, auto b) {
      return CGAL::compare_distance_to_point(s.first, point(a, tr), point(b, tr)) == CGAL::SMALLER; });
    for(std::size_t i = 0; i + 1 < on.size(); ++i) {
      bool found = false;
      for(auto e : incident_constrained_edges(on[i], tr))
        found |= (source(e, tr) == on[i + 1] || target(e, tr) == on[i + 1]);
      CHECK(found);
    }
  }

  std::size_t n_constrained = 0;
  for(auto e : edges(tr)) n_constrained += is_constrained(e, tr) ? 1 : 0;
  CHECK(n_constrained == constrained_edges(tr).size());
  for(auto e : constrained_edges(tr)) {
    CHECK(get(constrained_edge_map(tr), e));
    const auto a = source(e, tr), b = target(e, tr);
    bool covered = false;
    for(const Seg<P>& s : segs)
      covered |= on_segment(s.first, s.second, point(a, tr)) && on_segment(s.first, s.second, point(b, tr));
    CHECK(covered);
  }

  if(delaunay && d == 2)
    for(auto f : finite_faces(tr)) {
      const P& A = point(f, 0, tr); const P& B = point(f, 1, tr); const P& C = point(f, 2, tr);
      const P G = three_times_centroid(A, B, C);
      for(auto v : finite_vertices(tr)) {
        if(CGAL::side_of_oriented_circle(A, B, C, point(v, tr)) != CGAL::ON_POSITIVE_SIDE) continue;
        bool blocked = false;
        for(const Seg<P>& s : segs)
          blocked |= blocks(G, scale(point(v, tr), 3), Seg<P>{ scale(s.first, 3), scale(s.second, 3) });
        CHECK(blocked);
      }
    }
}

} // namespace test_itr

#endif
