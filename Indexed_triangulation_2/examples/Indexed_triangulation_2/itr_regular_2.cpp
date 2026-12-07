#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Indexed_regular_triangulation_2.h>

#include <cstdlib>
#include <iostream>
#include <vector>

using K      = CGAL::Exact_predicates_inexact_constructions_kernel;
using Point  = K::Point_2;
using WPoint = K::Weighted_point_2;
using RT     = CGAL::Indexed_regular_triangulation_2<K>;
using vertex_descriptor = RT::vertex_descriptor;

int main()
{
  // A grid of points with weight 0, and a few heavy points that hide some of them.
  std::vector<WPoint> points;
  for(int x = 0; x < 5; ++x)
    for(int y = 0; y < 5; ++y)
      points.push_back(WPoint(Point(x, y), 0));
  points.push_back(WPoint(Point(1.5, 1.5), 2.));
  points.push_back(WPoint(Point(3, 3), 1.5));     // same position as a grid point, heavier
  points.push_back(WPoint(Point(2.5, 1), -1.));   // negative weight: hidden

  RT rt;
  auto id = rt.tds().add_property_map<vertex_descriptor, std::size_t>("v:id").first;
  for(std::size_t i = 0; i < points.size(); ++i)
    put(id, insert(points[i], rt), i);

  std::cout << number_of_finite_vertices(rt) << " visible vertices, "
            << number_of_finite_faces(rt) << " finite faces" << std::endl;

  // Hidden points keep a vertex: their data is still available.
  for(vertex_descriptor v : hidden_vertices(rt))
    std::cout << "point " << get(id, v) << " (" << point(v, rt) << ") is hidden, in a face of the points"
              << " " << get(id, vertex(hiding_face(v, rt), 0, rt))
              << " " << get(id, vertex(hiding_face(v, rt), 1, rt))
              << " " << get(id, vertex(hiding_face(v, rt), 2, rt)) << std::endl;

  // Removing the heavy point (1.5, 1.5) reveals the points it hides, which keep their ids.
  for(vertex_descriptor v : finite_vertices(rt))
    if(get(id, v) == 25) { remove(v, rt); break; }
  std::cout << "after removing point 25: " << number_of_finite_vertices(rt) << " visible vertices; hidden:";
  for(vertex_descriptor v : hidden_vertices(rt)) std::cout << " " << get(id, v);
  std::cout << std::endl;

  return (is_valid(rt) && is_regular(rt)) ? EXIT_SUCCESS : EXIT_FAILURE;
}
