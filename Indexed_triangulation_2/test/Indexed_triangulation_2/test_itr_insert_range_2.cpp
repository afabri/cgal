// insert(first, last, tr): sorted with spatial_sort(), but for the basic
// variant, which keeps the order of insertion.

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Indexed_triangulation_2.h>
#include <CGAL/Indexed_regular_triangulation_2.h>
#include <CGAL/Indexed_constrained_triangulation_2.h>
#include <CGAL/Indexed_periodic_triangulation_2.h>
#include "test_itr_utilities.h"

#include <cmath>
#include <iostream>
#include <random>
#include <set>
#include <vector>

// Integer coordinates: exact predicates suffice.
using K      = CGAL::Exact_predicates_inexact_constructions_kernel;
using Point  = K::Point_2;
using WPoint = K::Weighted_point_2;

std::vector<Point> random_points(std::mt19937& rng, int n, int range)
{
  std::vector<Point> pts;
  for(int i = 0; i < n; ++i) pts.push_back(Point(int(rng() % range), int(rng() % range)));
  return pts;
}

// The length of the path through the vertices in the order of their indices:
// short if they were inserted along a space-filling curve.
template <class T>
double path_length(const T& tr)
{
  double len = 0;
  bool first = true;
  Point prev;
  for(auto v : vertices(tr)) {
    const Point p = tr.geom_traits().construct_point_2_object()(point(v, tr));
    if(!first) len += std::sqrt(CGAL::to_double(CGAL::squared_distance(prev, p)));
    prev = p;
    first = false;
  }
  return len;
}

double path_length(const std::vector<Point>& pts)
{
  double len = 0;
  for(std::size_t i = 1; i < pts.size(); ++i) len += std::sqrt(CGAL::to_double(CGAL::squared_distance(pts[i - 1], pts[i])));
  return len;
}

int main()
{
  std::mt19937 rng(23);

  // Basic variant: the order is kept, so the result is the one of inserting
  // the points one by one, each located from the vertex of the previous one.
  {
    using Tr = CGAL::Indexed_triangulation_2<K>;
    const std::vector<Point> pts = random_points(rng, 2000, 1000);
    Tr a, b;
    CHECK(insert(pts.begin(), pts.end(), a) == std::set<Point>(pts.begin(), pts.end()).size());
    Tr::face_descriptor hint;
    for(const Point& p : pts) {
      const auto v = insert(p, b, hint);
      hint = face(v, b);
    }
    CHECK(is_valid(a, true));
    CHECK(num_vertices(a) == num_vertices(b) && num_faces(a) == num_faces(b));
    for(auto v : vertices(a.tds())) if(!CGAL::is_infinite(v, a)) CHECK(point(v, a) == point(v, b));
    for(auto f : faces(a.tds()))
      for(int i = 0; i < 3; ++i) CHECK(vertex(f, i, a) == vertex(f, i, b));
    std::cout << "basic: input order kept\n";
  }

  // Delaunay: sorted; the vertices follow a space-filling curve.
  {
    using DT = CGAL::Indexed_Delaunay_triangulation_2<K>;
    std::vector<Point> pts = random_points(rng, 20000, 100000);
    for(int i = 0; i < 100; ++i) pts.push_back(pts[rng() % pts.size()]);     // duplicates
    DT dt;
    const std::size_t n = insert(pts.begin(), pts.end(), dt);
    CHECK(n == std::set<Point>(pts.begin(), pts.end()).size());
    CHECK(n == CGAL::number_of_finite_vertices(dt));
    CHECK(is_valid(dt, true) && is_delaunay(dt, true));
    for(const Point& p : pts) CHECK(locate(p, dt).type == CGAL::Locate_type::VERTEX);
    const double sorted = path_length(dt), unsorted = path_length(pts);
    std::cout << "Delaunay: path through the vertices " << sorted << ", through the input " << unsorted << "\n";
    CHECK(sorted < unsorted / 10);
    // a second range into a non-empty triangulation
    const std::vector<Point> more = random_points(rng, 5000, 100000);
    std::set<Point> all(pts.begin(), pts.end());
    std::size_t fresh = 0;
    for(const Point& p : more) fresh += all.insert(p).second ? 1 : 0;
    CHECK(insert(more.begin(), more.end(), dt) == fresh);
    CHECK(is_valid(dt, true) && is_delaunay(dt, true));
    // an empty range, and a range of input iterators of another container
    CHECK(insert(more.end(), more.end(), dt) == 0);
    const std::set<Point> s{ Point(-1, -1), Point(-2, 5) };
    CHECK(insert(s.begin(), s.end(), dt) == 2 && is_delaunay(dt, true));
  }

  // Regular: the weighted points are sorted on their bare points.
  {
    using RT = CGAL::Indexed_regular_triangulation_2<K>;
    std::vector<WPoint> pts;
    for(const Point& p : random_points(rng, 5000, 2000)) pts.push_back(WPoint(p, int(rng() % 3000)));
    RT rt;
    const std::size_t n = insert(pts.begin(), pts.end(), rt);
    CHECK(n + 1 == rt.tds().number_of_vertices());
    CHECK(is_valid(rt, true) && is_regular(rt, true));
    std::cout << "regular ok\n";
  }

  // Constrained Delaunay: the points of a range around existing constraints.
  {
    using CDT = CGAL::Indexed_constrained_Delaunay_triangulation_2<K>;
    CDT cdt;
    insert_constraint(Point(0, 0), Point(1000, 1000), cdt);
    insert_constraint(Point(0, 1000), Point(400, 600), cdt);
    const std::vector<Point> pts = random_points(rng, 5000, 1001);
    insert(pts.begin(), pts.end(), cdt);
    CHECK(is_valid(cdt, true) && is_delaunay(cdt, true));
    CHECK(test_itr::sum_of_degrees(cdt) > 0 && !constrained_edges(cdt).empty());
    std::size_t on = 0;
    for(auto e : constrained_edges(cdt)) {
      const Point a = point(source(e, cdt), cdt), b = point(target(e, cdt), cdt);
      CHECK(test_itr::on_segment(Point(0, 0), Point(1000, 1000), a) || test_itr::on_segment(Point(0, 1000), Point(400, 600), a));
      CHECK(test_itr::on_segment(Point(0, 0), Point(1000, 1000), b) || test_itr::on_segment(Point(0, 1000), Point(400, 600), b));
      ++on;
    }
    CHECK(on >= 2);
    std::cout << "constrained Delaunay ok\n";
  }

  // Periodic: sorted too.
  {
    using PT = CGAL::Indexed_periodic_Delaunay_triangulation_2<K>;
    std::uniform_real_distribution<double> u(0, 1);
    std::vector<Point> pts;
    for(int i = 0; i < 3000; ++i) pts.push_back(Point(u(rng), u(rng)));
    PT pt;
    insert(pts.begin(), pts.end(), pt);
    CHECK(is_valid(pt, true) && is_delaunay(pt, true));
    for(const Point& p : pts) CHECK(locate(p, pt).type == CGAL::Locate_type::VERTEX);
    std::cout << "periodic ok\n";
  }

  std::cout << "all tests passed\n";
}
