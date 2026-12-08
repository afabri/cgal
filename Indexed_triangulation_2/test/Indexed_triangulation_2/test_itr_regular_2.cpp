#include <CGAL/Indexed_regular_triangulation_2.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include "test_itr_utilities.h"

#include <cstdlib>
#include <iostream>
#include <random>
#include <vector>

// Only power tests on input points: exact predicates suffice.
using K      = CGAL::Exact_predicates_inexact_constructions_kernel;
using Point  = K::Point_2;
using WPoint = K::Weighted_point_2;
using RT = CGAL::Indexed_regular_triangulation_2<K>;

// Global regularity, brute force: no weighted point (visible or hidden) is
// below the lifted plane of a finite face, or below the lifted segment of a
// finite edge in dimension 1.
void brute_force(const RT& rt, const std::vector<WPoint>& pts)
{
  CHECK(is_valid(rt, true));
  CHECK(is_regular(rt, true));
  K k;
  const auto power = k.power_side_of_oriented_power_circle_2_object();
  const auto bounded = k.power_side_of_bounded_power_circle_2_object();
  const auto orient = k.orientation_2_object();

  if(dimension(rt) == 2)
    for(auto f : finite_faces(rt))
      for(const WPoint& q : pts)
        CHECK(power(point(f, 0, rt), point(f, 1, rt), point(f, 2, rt), q) != CGAL::ON_POSITIVE_SIDE);
  if(dimension(rt) == 1)
    for(auto f : finite_faces(rt)) {
      const WPoint& a = point(vertex(f, 0, rt), rt);
      const WPoint& b = point(vertex(f, 1, rt), rt);
      for(const WPoint& q : pts) {
        CHECK(orient(a.point(), b.point(), q.point()) == CGAL::COLLINEAR);
        if(CGAL::collinear_are_ordered_along_line(a.point(), q.point(), b.point())) CHECK(bounded(a, b, q) != CGAL::ON_BOUNDED_SIDE);
      }
    }

  // every input point has a vertex (visible or hidden), and the counts match
  std::size_t hidden = 0;
  for(auto v : hidden_vertices(rt)) { CHECK(is_hidden(v, rt)); ++hidden; }
  CHECK(CGAL::number_of_finite_vertices(rt) + hidden + 1 == rt.tds().number_of_vertices());
  CHECK(rt.tds().number_of_vertices() == pts.size() + 1);
}

void run(const std::vector<WPoint>& pts, bool each_step)
{
  RT rt;
  std::vector<WPoint> done;
  for(const WPoint& p : pts) {
    insert(p, rt);
    done.push_back(p);
    if(each_step) brute_force(rt, done);
  }
  brute_force(rt, pts);
}

int main()
{
  std::mt19937 rng(11);

  // collinear first (dimension 1 hiding), then off the line
  for(int t = 0; t < 40; ++t) {
    std::vector<WPoint> pts;
    for(int i = 0; i < 12; ++i)
      pts.push_back(WPoint(Point(3 * int(rng() % 20), 5), int(rng() % 60)));
    for(int i = 0; i < 12; ++i)
      pts.push_back(WPoint(Point(int(rng() % 60), int(rng() % 30)), int(rng() % 60)));
    run(pts, true);
  }
  std::cout << "collinear starts ok\n";

  // small grids with large weights: many hidden points, equal bare points, cocircular cases
  for(int t = 0; t < 200; ++t) {
    const int range = (t % 2) ? 6 : 40;
    const int wmax = (t % 3 == 0) ? 1 : (t % 3 == 1 ? 30 : 400);
    std::vector<WPoint> pts;
    const int n = 1 + int(rng() % 70);
    for(int i = 0; i < n; ++i)
      pts.push_back(WPoint(Point(int(rng() % range), int(rng() % range)), int(rng() % wmax)));
    run(pts, t < 60);
  }
  std::cout << "random weighted inputs ok\n";

  // larger run, copy, hidden vertices keep their user data
  {
    std::vector<WPoint> pts;
    for(int i = 0; i < 3000; ++i)
      pts.push_back(WPoint(Point(int(rng() % 2000), int(rng() % 2000)), int(rng() % 20000)));
    RT rt;
    auto info = rt.tds().add_property_map<RT::vertex_descriptor, int>("v:info", -1).first;
    for(int i = 0; i < int(pts.size()); ++i) put(info, insert(pts[i], rt), i);
    brute_force(rt, pts);
    std::size_t h = 0;
    for(auto v : hidden_vertices(rt)) { CHECK(get(info, v) >= 0); ++h; }
    RT copy = rt;
    CHECK(is_valid(copy, true) && is_regular(copy, true));
    std::cout << "V=" << CGAL::number_of_finite_vertices(rt) << " hidden=" << h << " large run ok\n";
  }
  std::cout << "all tests passed\n";
}
