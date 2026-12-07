#include <CGAL/Indexed_constrained_triangulation_plus_2.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include "test_itr_utilities.h"

#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <map>
#include <random>
#include <vector>

// Crossing polylines with Exact_intersections_tag: the intersection points are
// constructed and compared exactly with the input polylines, which needs
// exact constructions.
using K = CGAL::Exact_predicates_exact_constructions_kernel;
using Point = K::Point_2;
using CDTP  = CGAL::Indexed_constrained_Delaunay_triangulation_plus_2<K, CGAL::Exact_intersections_tag>;
using V = CDTP::vertex_descriptor;
using test_itr::on_segment;

// Polyline constraint stored by the test, for brute-force comparisons
struct Input { std::vector<Point> pts; bool closed; CGAL::Constraint_id id; };

void check(const CDTP& tr, const std::vector<Input>& inputs)
{
  CHECK(is_valid(tr, true));
  CHECK(is_delaunay(tr, true));
  CHECK(number_of_constraints(tr) == inputs.size());

  std::map<std::pair<V, V>, std::size_t> count;   // subconstraint -> number of passes
  for(const Input& in : inputs) {
    const auto vs = vertices_in_constraint(in.id, tr);
    std::vector<Point> poly = in.pts;
    if(in.closed) poly.push_back(in.pts.front());
    // the vertices follow the polyline: each consecutive pair is on one segment, in order
    std::size_t seg = 0;
    CHECK(point(vs.front(), tr) == poly.front());
    CHECK(point(vs.back(), tr) == poly.back());
    for(std::size_t i = 0; i + 1 < vs.size(); ++i) {
      const Point& p = point(vs[i], tr); const Point& q = point(vs[i + 1], tr);
      while(seg + 1 < poly.size() && !(on_segment(poly[seg], poly[seg + 1], p) && on_segment(poly[seg], poly[seg + 1], q))) ++seg;
      CHECK(seg + 1 < poly.size());
      // no vertex strictly between two consecutive vertices of the constraint
      for(auto w : finite_vertices(tr))
        if(w != vs[i] && w != vs[i + 1]) CHECK(!(on_segment(p, q, point(w, tr))));
      const auto e = CDTP::Variant_tag::find_any_edge(vs[i], vs[i + 1], tr);
      CHECK(e && is_constrained(e->first, e->second, tr));
      ++count[std::minmax(vs[i], vs[i + 1])];
    }
    // every input point is a vertex of the constraint
    for(const Point& p : in.pts) {
      bool found = false;
      for(V v : vs) found |= (point(v, tr) == p);
      CHECK(found);
    }
  }
  // the enclosing constraints are exactly the passes counted above
  std::size_t nsub = 0;
  for(auto [u, w] : subconstraints(tr)) {
    ++nsub;
    CHECK(number_of_enclosing_constraints(u, w, tr) == count[std::minmax(u, w)]);
  }
  CHECK(nsub == count.size());
  CHECK(constrained_edges(tr).size() == count.size());
}

int main()
{
  std::mt19937 rng(17);
  for(int t = 0; t < 80; ++t) {
    CDTP tr;
    std::vector<Input> inputs;
    for(int c = 0; c < 8; ++c) {
      // polylines with axis-parallel, diagonal and arbitrary steps on a small
      // grid: they overlap, touch and cross, at constructed points
      Input in;
      in.closed = (rng() % 4 == 0);
      int x = int(rng() % 30), y = int(rng() % 30);
      in.pts.push_back(Point(x, y));
      const int n = 1 + int(rng() % 4);
      for(int i = 0; i < n; ++i) {
        const int d = 1 + int(rng() % 10);
        switch(rng() % 5) {
        case 0: x += d; break;
        case 1: y += d; break;
        case 2: x -= d; break;
        case 3: x += d; y += d; break;
        default: x = int(rng() % 30); y = int(rng() % 30); break;
        }
        if(!(Point(x, y) == in.pts.back())) in.pts.push_back(Point(x, y));
      }
      if(in.pts.size() < 2) continue;
      if(in.closed && in.pts.size() < 3) in.closed = false;
      // a closed polyline whose closing segment overlaps itself is fine too
      in.id = insert_polyline_constraint(in.pts.begin(), in.pts.end(), tr, in.closed);
      inputs.push_back(in);
      if(t < 30) check(tr, inputs);
      // a point, sometimes on a constraint
      insert(Point(int(rng() % 30), int(rng() % 30)), tr);
      if(t < 30) check(tr, inputs);
    }
    check(tr, inputs);

    // copies keep the hierarchy
    CDTP copy = tr;
    check(copy, inputs);

    // remove constraints in random order
    std::shuffle(inputs.begin(), inputs.end(), rng);
    while(!inputs.empty()) {
      remove_constraint(inputs.back().id, tr);
      inputs.pop_back();
      check(tr, inputs);
    }
    CHECK(constrained_edges(tr).empty());
  }
  std::cout << "polylines, overlaps, intersections, removals ok\n";
  std::cout << "all tests passed\n";
}
