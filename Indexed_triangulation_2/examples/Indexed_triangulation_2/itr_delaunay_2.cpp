#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Indexed_triangulation_2.h>

#include <cstdlib>
#include <iostream>
#include <vector>

using K     = CGAL::Exact_predicates_inexact_constructions_kernel;
using Point = K::Point_2;
using DT    = CGAL::Indexed_Delaunay_triangulation_2<K>;
using vertex_descriptor = DT::vertex_descriptor;
using face_descriptor   = DT::face_descriptor;

int main()
{
  const std::vector<Point> points = { { 0, 0 }, { 4, 0 }, { 2, 3 }, { 1, 1 },
                                      { 3, 1 }, { 2, -2 }, { 5, 4 }, { -1, 3 } };

  DT dt;

  // Vertices are indices: data attached to them is a property map of the data structure.
  auto label = dt.tds().add_property_map<vertex_descriptor, int>("v:label", -1).first;
  for(std::size_t i = 0; i < points.size(); ++i)
    put(label, insert(points[i], dt), int(i));

  std::cout << number_of_finite_vertices(dt) << " vertices, "
            << number_of_finite_faces(dt) << " finite faces" << std::endl;

  // The finite vertices are all the vertices but the infinite one, which is vertex 0.
  for(vertex_descriptor v : finite_vertices(dt)) {
    std::cout << "point " << get(label, v) << " (" << point(v, dt) << ") is adjacent to";
    for(vertex_descriptor w : vertices_around_vertex(v, dt))
      if(is_infinite(w, dt)) std::cout << " infinity";
      else                   std::cout << " " << get(label, w);
    std::cout << std::endl;
  }

  // Point location returns the kind of location, a face, and an index.
  const auto lr = locate(Point(2, 2), dt);
  if(lr.type == CGAL::Locate_type::FACE) {
    std::cout << "(2, 2) is in the face of the points";
    for(int i = 0; i < 3; ++i) std::cout << " " << get(label, vertex(lr.face, i, dt));
    std::cout << std::endl;
  }

  // Data attached to faces works the same way.
  auto area = dt.tds().add_property_map<face_descriptor, double>("f:area", 0.).first;
  double total = 0;
  for(face_descriptor f : finite_faces(dt)) {
    const Point& a = point(f, 0, dt);
    const Point& b = point(f, 1, dt);
    const Point& c = point(f, 2, dt);
    put(area, f, ((b.x() - a.x()) * (c.y() - a.y()) - (b.y() - a.y()) * (c.x() - a.x())) / 2);
    total += get(area, f);
  }
  std::cout << "area of the convex hull: " << total << std::endl;

  // Removal keeps the indices of the other vertices: their labels stay valid.
  for(vertex_descriptor v : finite_vertices(dt))
    if(get(label, v) == 3) { remove(v, dt); break; }
  std::cout << "after removing point 3:";
  for(vertex_descriptor v : finite_vertices(dt)) std::cout << " " << get(label, v);
  std::cout << std::endl;

  return (is_valid(dt) && is_delaunay(dt)) ? EXIT_SUCCESS : EXIT_FAILURE;
}
