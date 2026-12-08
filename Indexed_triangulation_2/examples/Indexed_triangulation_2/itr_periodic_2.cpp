#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Indexed_periodic_triangulation_2.h>

#include <cstdlib>
#include <iostream>
#include <random>

using K     = CGAL::Exact_predicates_inexact_constructions_kernel;
using Point = K::Point_2;
using PDT   = CGAL::Indexed_periodic_Delaunay_triangulation_2<K>;
using Space = PDT::Space_type;

int main()
{
  // The flat torus [0, 1) x [0, 1). The triangulation starts with a 4 x 4 grid
  // of dummy points, which makes it a simplicial complex from the beginning.
  PDT pdt(K(), Space(0., 0., 1.));

  // Coordinates are multiples of 1/1024, so that translating points by the
  // period is exact with double coordinates.
  std::mt19937 rng(42);
  for(int i = 0; i < 100; ++i)
    insert(Point((rng() % 1024) / 1024., (rng() % 1024) / 1024.), pdt);

  // A triangulation of the torus has twice as many faces as vertices.
  std::cout << number_of_finite_vertices(pdt) << " vertices, " << number_of_finite_faces(pdt) << " faces" << std::endl;

  // The points of a face are given in the frame of the face: across the border
  // of the domain, some of them are translated by the period.
  int across = 0;
  for(auto f : faces(pdt)) {
    bool translated = false;
    for(int i = 0; i < 3; ++i)
      translated |= !(point(f, i, pdt) == point(vertex(f, i, pdt), pdt));
    across += translated ? 1 : 0;
  }
  std::cout << across << " faces cross the border of the domain" << std::endl;

  return (is_valid(pdt) && is_delaunay(pdt)) ? EXIT_SUCCESS : EXIT_FAILURE;
}
