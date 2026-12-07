#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Indexed_constrained_triangulation_plus_2.h>

#include <cstdlib>
#include <iostream>
#include <vector>

using K     = CGAL::Exact_predicates_inexact_constructions_kernel;
using Point = K::Point_2;
using CDTP  = CGAL::Indexed_constrained_Delaunay_triangulation_plus_2<K, CGAL::Exact_predicates_tag>;

void print(const char* name, CGAL::Constraint_id cid, const CDTP& cdtp)
{
  std::cout << name << " (" << cid << "):";
  for(auto v : vertices_in_constraint(cid, cdtp)) std::cout << " (" << point(v, cdtp) << ")";
  std::cout << std::endl;
}

int main()
{
  CDTP cdtp;

  // Two polylines which share the segment from (2, 0) to (4, 0) ...
  const std::vector<Point> a = { { 0, 0 }, { 4, 0 }, { 4, 4 } };
  const std::vector<Point> b = { { 2, 0 }, { 6, 0 }, { 6, 3 } };
  // ... and a closed polyline which crosses both of them.
  const std::vector<Point> c = { { 3, -1 }, { 5, -1 }, { 5, 2 }, { 3, 2 } };

  const CGAL::Constraint_id ca = insert_polyline_constraint(a.begin(), a.end(), cdtp);
  const CGAL::Constraint_id cb = insert_polyline_constraint(b.begin(), b.end(), cdtp);
  const CGAL::Constraint_id cc = insert_polyline_constraint(c.begin(), c.end(), cdtp, true /*closed*/);

  // Each constraint knows all its vertices: input points, vertices of the
  // other constraints lying on it, and intersection points.
  print("a", ca, cdtp);
  print("b", cb, cdtp);
  print("c", cc, cdtp);

  // The overlapping part is a subconstraint of both a and b.
  for(auto [u, w] : subconstraints(cdtp))
    if(number_of_enclosing_constraints(u, w, cdtp) > 1)
      std::cout << "(" << point(u, cdtp) << ") - (" << point(w, cdtp) << ") is in "
                << number_of_enclosing_constraints(u, w, cdtp) << " constraints" << std::endl;

  // A point inserted on the shared part splits it in both constraints;
  // removing it joins them again.
  const auto s = insert(Point(2.5, 0), cdtp);
  std::cout << "with (2.5 0), a has " << vertices_in_constraint(ca, cdtp).size() << " vertices" << std::endl;
  remove(s, cdtp);
  std::cout << "without it, a has " << vertices_in_constraint(ca, cdtp).size() << " vertices" << std::endl;

  // Removing a keeps the shared part constrained, since b still goes through it.
  remove_constraint(ca, cdtp);
  std::cout << number_of_constraints(cdtp) << " constraints, "
            << constrained_edges(cdtp).size() << " constrained edges after removing a" << std::endl;

  return (is_valid(cdtp) && is_delaunay(cdtp)) ? EXIT_SUCCESS : EXIT_FAILURE;
}
