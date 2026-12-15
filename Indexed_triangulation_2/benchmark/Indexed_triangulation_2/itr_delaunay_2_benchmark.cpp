#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Indexed_triangulation_2.h>
#include <CGAL/Timer.h>
#include <CGAL/IO/read_points.h>


#include <iostream>
#include <fstream>
#include <vector>

using K     = CGAL::Exact_predicates_inexact_constructions_kernel;
using Point_2 = K::Point_2;
using Point_3 = K::Point_3;
using DT    = CGAL::Indexed_Delaunay_triangulation_2<K>;

struct Project_xy_map
{
  using key_type   = Point_2;
  using value_type = Point_3;
  using reference  = Point_3;
  using category   = boost::writable_property_map_tag;

  friend void put(const Project_xy_map&, Point_2& p2, const Point_3& p3)
  {
    p2 = Point_2(p3.x(), p3.y());
  }
};

int main(int argc, char* argv[])
{
  std::vector<Point_2> points;
  if(!CGAL::IO::read_points(argv[1],
                            std::back_inserter(points),
                            CGAL::parameters::point_map(Project_xy_map())))
  {
    std::cerr << "Error: cannot read " << argv[1] << std::endl;
    return EXIT_FAILURE;
  }
  CGAL::Timer t;
  t.start();
  DT dt;
  insert(points.begin(), points.end(), dt);
  t.stop();

  std::cout << t.time() << " seconds\n";

  std::cout << number_of_finite_vertices(dt) << " vertices, "
            << number_of_finite_faces(dt) << " finite faces" << std::endl;


  return 0;
}
