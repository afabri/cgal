#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Indexed_constrained_triangulation_2.h>
#include "test_itr_constrained_checks.h"

#include <cstdlib>
#include <iostream>
#include <random>
#include <vector>

// Constraints which do not cross, or cross without constructing points
// (exceptions), and Exact_predicates_tag: exact predicates suffice.
using K     = CGAL::Exact_predicates_inexact_constructions_kernel;
using Point = K::Point_2;
using Seg   = test_itr::Seg<Point>;
using CDT   = CGAL::Indexed_constrained_Delaunay_triangulation_2<K>;
using CT    = CGAL::Indexed_constrained_triangulation_2<K>;
using CDTs  = CGAL::Indexed_constrained_Delaunay_triangulation_2<K, CGAL::No_constraint_intersection_tag>;
using CDTp  = CGAL::Indexed_constrained_Delaunay_triangulation_2<K, CGAL::Exact_predicates_tag>;

using test_itr::check_constrained;
using test_itr::proper_crossing;

Point random_point(std::mt19937& rng, int range) { return Point(int(rng() % range), int(rng() % range)); }

template <class T>
void random_run(std::mt19937& rng, int range, int npoints, int nsegs, bool delaunay, bool step)
{
  T tr;
  std::vector<Seg> accepted;
  for(int i = 0; i < npoints; ++i) insert(random_point(rng, range), tr);
  for(int i = 0; i < nsegs; ++i) {
    const Seg s{ random_point(rng, range), random_point(rng, range) };
    if(s.first == s.second) continue;
    bool crosses = false;
    for(const Seg& t : accepted) crosses |= proper_crossing(s, t);
    if(crosses) continue;
    try { insert_constraint(s.first, s.second, tr); }
    catch(...) {
      std::cerr << "unexpected exception inserting " << s.first << " - " << s.second << "\n";
      std::exit(1);
    }
    accepted.push_back(s);
    if(step) check_constrained(tr, accepted, delaunay);
    insert(random_point(rng, range), tr);          // sometimes on a constraint
    if(step) check_constrained(tr, accepted, delaunay);
  }
  check_constrained(tr, accepted, delaunay);
}

// Crossing constraints with Exact_predicates_tag: the intersection points are
// rounded, so the brute-force comparison with the input segments is not
// meaningful; the triangulation must stay valid and constrained Delaunay.
void approximate_crossings_run(std::mt19937& rng)
{
  CDTp tr;
  std::size_t nsegs = 0;
  for(int i = 0; i < 15; ++i) {
    const Point a(int(rng() % 1000), int(rng() % 1000)), b(int(rng() % 1000), int(rng() % 1000));
    if(a == b) continue;
    insert_constraint(a, b, tr);
    ++nsegs;
    CHECK(is_valid(tr, true));
    CHECK(is_delaunay(tr, true));
  }
  CHECK(nsegs == 0 || !constrained_edges(tr).empty());
}

int main()
{
  std::mt19937 rng(5);

  for(int t = 0; t < 150; ++t) {
    const int range = (t % 2) ? 8 : 40;
    random_run<CDT>(rng, range, int(rng() % 40), 1 + int(rng() % 25), true, t < 50);
    random_run<CT>(rng, range, int(rng() % 40), 1 + int(rng() % 25), false, t < 50);
  }
  std::cout << "non-crossing constraints ok\n";

  // crossings: exception with the non-constructing tags
  {
    CDT tr;
    insert_constraint(Point(0, 0), Point(10, 10), tr);
    bool thrown = false;
    try { insert_constraint(Point(0, 10), Point(10, 0), tr); } catch(const CGAL::Constraint_intersection_exception&) { thrown = true; }
    CHECK(thrown && is_valid(tr, true));
    // overlap and passing through a constrained vertex are fine with the default tag
    insert_constraint(Point(5, 5), Point(20, 20), tr);
    insert_constraint(Point(5, 0), Point(5, 10), tr);
    CHECK(is_valid(tr, true));

    CDTs strict;
    insert_constraint(Point(0, 0), Point(10, 10), strict);
    insert_constraint(Point(10, 10), Point(20, 0), strict);               // common endpoint: fine
    for(auto s : { Seg{ Point(5, 5), Point(20, 20) }, Seg{ Point(5, 0), Point(5, 10) }, Seg{ Point(0, 10), Point(10, 0) } }) {
      thrown = false;
      try { insert_constraint(s.first, s.second, strict); } catch(const CGAL::Constraint_intersection_exception&) { thrown = true; }
      CHECK(thrown && is_valid(strict, true));
    }
    std::cout << "intersection tags ok\n";
  }

  for(int t = 0; t < 40; ++t) approximate_crossings_run(rng);
  std::cout << "Exact_predicates_tag crossings ok\n";

  // dimension 1, then 2
  {
    CDT tr;
    insert_constraint(Point(0, 0), Point(10, 0), tr);
    insert_constraint(Point(5, 0), Point(20, 0), tr);
    insert(Point(7, 0), tr);
    std::vector<Seg> segs{ { Point(0, 0), Point(10, 0) }, { Point(5, 0), Point(20, 0) } };
    CHECK(dimension(tr) == 1);
    check_constrained(tr, segs, true);
    insert(Point(3, 5), tr);
    CHECK(dimension(tr) == 2);
    check_constrained(tr, segs, true);
    insert_constraint(Point(3, 5), Point(3, 0), tr);   // ends on the constraint y = 0
    segs.push_back({ Point(3, 5), Point(3, 0) });
    check_constrained(tr, segs, true);
    std::cout << "dimension 1 ok\n";
  }
  std::cout << "all tests passed\n";
}
