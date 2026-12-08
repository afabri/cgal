#include <CGAL/Indexed_periodic_triangulation_2.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include "test_itr_utilities.h"

#include <cstdlib>
#include <iostream>
#include <random>
#include <set>
#include <vector>

// The periodic copies of the points are translations by multiples of the
// period; with integer coordinates and an integer period they are computed
// exactly, so exact predicates suffice.
using K     = CGAL::Exact_predicates_inexact_constructions_kernel;
using Point = K::Point_2;
using Space = CGAL::Flat_torus_space<K::FT>;
using PTr  = CGAL::Indexed_periodic_triangulation_2<K>;
using PDTr = CGAL::Indexed_periodic_Delaunay_triangulation_2<K>;
using test_itr::sum_of_degrees;

constexpr int C = 1200;   // period

template <class T>
void brute_force_checks(const T& tr, const std::vector<Point>& pts, bool delaunay)
{
  CHECK(is_valid(tr, true));
  CHECK(CGAL::number_of_finite_faces(tr) == 2 * CGAL::number_of_finite_vertices(tr)); // torus
  CHECK(CGAL::number_of_finite_vertices(tr) == tr.tds().number_of_vertices());       // nothing infinite
  CHECK(sum_of_degrees(tr) == 3 * CGAL::number_of_finite_faces(tr));

  std::set<Point> distinct;
  for(auto v : vertices(tr)) distinct.insert(point(v, tr));
  CHECK(distinct.size() == CGAL::number_of_finite_vertices(tr));                     // no duplicate vertex
  for(const Point& p : pts) CHECK(distinct.count(p) == 1);
  for(const Point& p : pts) CHECK(locate(p, tr).type == CGAL::Locate_type::VERTEX);

  if(!delaunay) return;
  CHECK(is_delaunay(tr, true));
  // global empty circle: every vertex, in every nearby period, against every face
  for(auto f : faces(tr))
    for(auto v : vertices(tr))
      for(int dx = -2; dx <= 2; ++dx)
        for(int dy = -2; dy <= 2; ++dy) {
          const Point q(point(v, tr).x() + dx * C, point(v, tr).y() + dy * C);
          CHECK(CGAL::side_of_oriented_circle(point(f, 0, tr), point(f, 1, tr), point(f, 2, tr), q) != CGAL::ON_POSITIVE_SIDE);
        }
}

template <class T>
void run(const std::vector<Point>& pts, bool delaunay, bool check_each_step)
{
  T tr(K(), Space(0, 0, C, 4));
  brute_force_checks(tr, {}, delaunay);           // the dummy grid alone
  std::vector<Point> inserted;
  for(const Point& p : pts) {
    insert(p, tr);
    inserted.push_back(p);
    if(check_each_step) brute_force_checks(tr, inserted, delaunay);
  }
  brute_force_checks(tr, pts, delaunay);
}

int main()
{
  std::mt19937 rng(2026);

  // degenerate inputs: coarse grids give points on dummy vertices, on edges,
  // and many cocircular configurations; fine grids give generic positions
  for(int trial = 0; trial < 120; ++trial) {
    const int step = (trial % 3 == 0) ? 300 : (trial % 3 == 1 ? 100 : 1);
    const int n = 1 + int(rng() % 60);
    std::vector<Point> pts;
    for(int i = 0; i < n; ++i)
      pts.push_back(Point(step * int(rng() % (C / step)), step * int(rng() % (C / step))));
    run<PTr>(pts, false, trial < 30);
    run<PDTr>(pts, true, trial < 30);
  }
  std::cout << "random periodic inputs ok\n";

  // points near the domain border: walks cross the frame boundaries
  {
    std::vector<Point> pts;
    for(int i = 0; i < 80; ++i) {
      const int a = int(rng() % 25), b = int(rng() % C);
      pts.push_back(i % 2 ? Point(a, b) : Point(C - 1 - a, b));
      pts.push_back(i % 2 ? Point(b, a) : Point(b, C - 1 - a));
    }
    run<PDTr>(pts, true, false);
    std::cout << "border points ok\n";
  }

  // larger run, range insertion, copy, move, clear
  {
    std::vector<Point> pts;
    for(int i = 0; i < 1500; ++i) pts.push_back(Point(int(rng() % C), int(rng() % C)));
    PDTr tr(K(), Space(0, 0, C, 4));
    insert(pts.begin(), pts.end(), tr);
    CHECK(is_valid(tr, true) && is_delaunay(tr, true));

    PDTr copy = tr;   // offsets are a face property: copied with the TDS, re-bound by the space
    CHECK(is_valid(copy, true) && is_delaunay(copy, true));
    insert(Point(C / 3 + 1, C / 7 + 1), copy);
    CHECK(is_valid(copy, true) && is_delaunay(copy, true));
    CHECK(is_valid(tr, true));

    PDTr moved = std::move(copy);
    CHECK(is_valid(moved, true) && is_delaunay(moved, true));
    CHECK(is_valid(copy, true) && CGAL::number_of_finite_vertices(copy) == 16);  // moved-from: dummy grid

    moved.clear();
    CHECK(is_valid(moved, true) && CGAL::number_of_finite_vertices(moved) == 16);
    std::cout << "V=" << CGAL::number_of_finite_vertices(tr) << " F=" << CGAL::number_of_finite_faces(tr) << " large run ok\n";
  }

  std::cout << "all tests passed\n";
}
