#ifndef CGAL_TEST_ITR_UTILITIES_H
#define CGAL_TEST_ITR_UTILITIES_H

// Helpers shared by the tests. The geometric helpers only use predicates of
// the kernel, so that the brute-force checks are exact with
// Exact_predicates_inexact_constructions_kernel as long as the tests use
// points whose coordinates are small integers (and only construct points by
// adding or scaling such coordinates), and exact with
// Exact_predicates_exact_constructions_kernel in general.

#include <CGAL/Indexed_triangulation_data_structure_2.h>
#include <boost/graph/graph_traits.hpp>
#include <CGAL/enum.h>
#include <CGAL/Kernel/global_functions_2.h>

#include <cstdlib>
#include <iostream>
#include <utility>

#define CHECK(x) do { if(!(x)) { std::cerr << "CHECK failed line " << __LINE__ << ": " #x "\n"; std::exit(1); } } while(0)

namespace test_itr {

// Generic code, written only with boost::graph_traits and the BGL free functions.
template <class G>
std::size_t sum_of_degrees(const G& g)
{
  std::size_t s = 0;
  for(typename boost::graph_traits<G>::vertex_descriptor v : vertices(g)) s += degree(v, g);
  return s;
}

template <class P>
using Seg = std::pair<P, P>;

// q on the closed segment [a, b]
template <class P>
bool on_segment(const P& a, const P& b, const P& q)
{
  return CGAL::collinear(a, b, q) && CGAL::collinear_are_ordered_along_line(a, q, b);
}

// q on the segment s, but not one of its endpoints
template <class P>
bool strictly_inside(const Seg<P>& s, const P& q)
{
  return on_segment(s.first, s.second, q) && !(q == s.first) && !(q == s.second);
}

// the interiors of s and t cross in a single point
template <class P>
bool proper_crossing(const Seg<P>& s, const Seg<P>& t)
{
  const auto o1 = CGAL::orientation(s.first, s.second, t.first), o2 = CGAL::orientation(s.first, s.second, t.second);
  const auto o3 = CGAL::orientation(t.first, t.second, s.first), o4 = CGAL::orientation(t.first, t.second, s.second);
  return o1 != CGAL::COLLINEAR && o2 != CGAL::COLLINEAR && o1 != o2 &&
         o3 != CGAL::COLLINEAR && o4 != CGAL::COLLINEAR && o3 != o4;
}

// s and t are collinear and share a part of positive length
template <class P>
bool overlap(const Seg<P>& s, const Seg<P>& t)
{
  if(!CGAL::collinear(s.first, s.second, t.first) || !CGAL::collinear(s.first, s.second, t.second)) return false;
  int n = 0;
  for(const P& p : { t.first, t.second }) n += strictly_inside(s, p);
  for(const P& p : { s.first, s.second }) n += strictly_inside(t, p);
  return n > 0 || (s.first == t.first && s.second == t.second) || (s.first == t.second && s.second == t.first);
}

// the segment (p, q) meets the closed segment s elsewhere than at q
template <class P>
bool blocks(const P& p, const P& q, const Seg<P>& s)
{
  if(proper_crossing(Seg<P>{ p, q }, s)) return true;
  for(const P& e : { s.first, s.second })
    if(!(e == q) && on_segment(p, q, e) && !(e == p)) return true;
  return false;
}

// Scaling and summing coordinates: exact with integer coordinates of
// moderate size, even with floating point coordinates.
template <class P>
P scale(const P& p, int s) { return P(p.x() * s, p.y() * s); }

template <class P>
P three_times_centroid(const P& a, const P& b, const P& c)
{ return P(a.x() + b.x() + c.x(), a.y() + b.y() + c.y()); }

} // namespace test_itr

#endif
