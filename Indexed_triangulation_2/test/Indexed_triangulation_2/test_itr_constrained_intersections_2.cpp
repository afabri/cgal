#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Indexed_constrained_triangulation_2.h>
#include "test_itr_constrained_checks.h"

#include <iostream>
#include <random>
#include <vector>

// Exact_intersections_tag constructs the intersection points of crossing
// constraints. The brute-force checks compare them exactly with the input
// segments, which needs exact constructions.
using K     = CGAL::Exact_predicates_exact_constructions_kernel;
using Point = K::Point_2;
using Seg   = test_itr::Seg<Point>;
using CDTx  = CGAL::Indexed_constrained_Delaunay_triangulation_2<K, CGAL::Exact_intersections_tag>;
using CTx   = CGAL::Indexed_constrained_triangulation_2<K, CGAL::Exact_intersections_tag>;

using test_itr::check_constrained;

template <class T>
void random_run(std::mt19937& rng, int range, int nsegs, bool delaunay, bool step)
{
  T tr;
  std::vector<Seg> segs;
  for(int i = 0; i < nsegs; ++i) {
    const Seg s{ Point(int(rng() % range), int(rng() % range)), Point(int(rng() % range), int(rng() % range)) };
    if(s.first == s.second) continue;
    insert_constraint(s.first, s.second, tr);
    segs.push_back(s);
    if(step) check_constrained(tr, segs, delaunay);
    insert(Point(int(rng() % range), int(rng() % range)), tr);
    if(step) check_constrained(tr, segs, delaunay);
  }
  check_constrained(tr, segs, delaunay);
}

int main()
{
  std::mt19937 rng(7);

  // small grid: crossings at constructed points, overlaps, segments through
  // intersection points; large range: generic crossings
  for(int t = 0; t < 60; ++t) {
    const int range = (t % 2) ? 8 : 200;
    random_run<CDTx>(rng, range, 1 + int(rng() % 14), true, t < 30);
    random_run<CTx>(rng, range, 1 + int(rng() % 14), false, t < 30);
  }
  std::cout << "constructed intersections ok\n";

  // a segment through an already constructed intersection point
  {
    CDTx tr;
    std::vector<Seg> segs{ { Point(0, 0), Point(3, 1) }, { Point(0, 1), Point(3, 0) }, { Point(0, 0.5), Point(3, 0.5) } };
    for(const Seg& s : segs) insert_constraint(s.first, s.second, tr);
    check_constrained(tr, segs, true);
    CHECK(CGAL::number_of_finite_vertices(tr) == 7);   // six endpoints and one common intersection
    std::cout << "concurrent constraints ok\n";
  }
  std::cout << "all tests passed\n";
}
