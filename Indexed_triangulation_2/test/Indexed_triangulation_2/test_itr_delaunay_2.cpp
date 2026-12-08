#include <CGAL/Indexed_triangulation_2.h>

#include <algorithm>
#include <type_traits>
#include <cstdlib>
#include <iostream>
#include <random>
#include <set>
#include <vector>

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include "test_itr_utilities.h"

// Only predicates on input points: exact predicates suffice.
using K     = CGAL::Exact_predicates_inexact_constructions_kernel;
using Point = K::Point_2;
using Tr  = CGAL::Indexed_triangulation_2<K>;
using DTr = CGAL::Indexed_Delaunay_triangulation_2<K>;
using test_itr::sum_of_degrees;

template <class T>
void brute_force_checks(const T& tr, const std::vector<Point>& pts, bool delaunay)
{
  CHECK(is_valid(tr, true));
  const std::set<Point> distinct(pts.begin(), pts.end());
  CHECK(CGAL::number_of_finite_vertices(tr) == distinct.size());

  for(const Point& p : pts) {                   // every input point is a vertex
    auto lr = locate(p, tr);
    CHECK(lr.type == CGAL::Locate_type::VERTEX);
  }
  if(!delaunay || dimension(tr) < 2) return;
  CHECK(is_delaunay(tr, true));
  for(auto f : faces(tr))                // global empty circle, brute force
    for(const Point& p : pts)
      CHECK(CGAL::side_of_oriented_circle(point(vertex(f, 0, tr), tr), point(vertex(f, 1, tr), tr),
                     point(vertex(f, 2, tr), tr), p) != CGAL::ON_POSITIVE_SIDE);
}

template <class T>
void run(std::vector<Point> pts, bool delaunay, bool check_each_step)
{
  T tr;
  std::vector<Point> inserted;
  for(const Point& p : pts) {
    insert(p, tr);
    inserted.push_back(p);
    if(check_each_step) brute_force_checks(tr, inserted, delaunay);
  }
  brute_force_checks(tr, pts, delaunay);
  if(dimension(tr) == 2) CHECK(sum_of_degrees(tr) == 2 * std::size_t(std::distance(edges(tr).begin(), edges(tr).end())));
}

int main()
{
  std::mt19937 rng(12345);

  // 1. dimension transitions and degenerate 1D cases
  {
    DTr tr;
    CHECK(dimension(tr) == -1 && is_valid(tr, true));
    insert(Point{ 0, 0 }, tr);  CHECK(dimension(tr) == 0 && is_valid(tr, true));
    insert(Point{ 0, 0 }, tr);  CHECK(number_of_finite_vertices(tr) == 1);  // duplicate
    insert(Point{ 4, 4 }, tr);  CHECK(dimension(tr) == 1 && is_valid(tr, true));
    insert(Point{ 2, 2 }, tr);  CHECK(is_valid(tr, true));                // on edge
    insert(Point{ -3, -3 }, tr); CHECK(is_valid(tr, true));               // beyond one end
    insert(Point{ 9, 9 }, tr);  CHECK(is_valid(tr, true));                // beyond the other
    insert(Point{ 4, 4 }, tr);  CHECK(number_of_finite_vertices(tr) == 5);
    insert(Point{ 0, 5 }, tr);  CHECK(dimension(tr) == 2 && is_valid(tr, true) && is_delaunay(tr, true));
    insert(Point{ 5, 0 }, tr);  CHECK(is_valid(tr, true) && is_delaunay(tr, true));
    std::cout << "dimension transitions ok\n";
  }

  // both orientations of the dimension-raising point, in both orders
  for(int sgn : { 1, -1 })
    for(int k = 0; k < 10; ++k) {
      std::vector<Point> pts;
      for(int i = 0; i < 6; ++i) pts.push_back({ i, 2 * i });
      std::shuffle(pts.begin(), pts.end(), rng);
      pts.push_back({ 3, 6 + sgn * 5 });
      run<Tr>(pts, false, true);
      run<DTr>(pts, true, true);
    }
  std::cout << "dimension raising, both sides ok\n";

  // 2. random points on a small grid: many duplicates, collinear and cocircular points
  for(int trial = 0; trial < 300; ++trial) {
    const int range = (trial % 3 == 0) ? 4 : (trial % 3 == 1 ? 12 : 1000);
    const int n = 1 + int(rng() % 80);
    std::vector<Point> pts;
    for(int i = 0; i < n; ++i) pts.push_back({ int(rng() % range), int(rng() % range) });
    run<Tr>(pts, false, trial < 60);
    run<DTr>(pts, true, trial < 60);
  }
  std::cout << "random degenerate inputs ok\n";

  // 3. points inserted from the inside out and from the outside in (hull growth)
  {
    std::vector<Point> spiral;
    for(int i = 1; i < 60; ++i) spiral.push_back({ (i % 2 ? 1 : -1) * i * 7 % 997, (i % 3 ? 1 : -1) * i * 13 % 991 });
    run<Tr>(spiral, false, true);
    run<DTr>(spiral, true, true);
    std::reverse(spiral.begin(), spiral.end());
    run<DTr>(spiral, true, true);
    std::cout << "hull growth ok\n";
  }

  // 4. larger run, range insertion, generic code, copy, move, user property maps
  {
    std::vector<Point> pts;
    for(int i = 0; i < 3000; ++i) pts.push_back({ int(rng() % 100000), int(rng() % 100000) });
    DTr tr;
    std::size_t added = insert(pts.begin(), pts.end(), tr);
    CHECK(added == CGAL::number_of_finite_vertices(tr));
    CHECK(is_valid(tr, true) && is_delaunay(tr, true));

    using V = boost::graph_traits<DTr>::vertex_descriptor;
    auto color = tr.tds().add_property_map<V, int>("v:color", 0).first;
    for(V v : vertices(tr)) put(color, v, int(degree(v, tr)));

    DTr copy = tr;
    CHECK(is_valid(copy) && is_delaunay(copy));
    auto ccolor = copy.tds().property_map<V, int>("v:color");
    CHECK(ccolor.has_value());
    for(V v : vertices(copy)) CHECK(get(*ccolor, v) == int(degree(v, copy)));

    insert(Point{ 50000, 50000 }, copy);         // copy is independent
    CHECK(number_of_finite_vertices(copy) == number_of_finite_vertices(tr) + 1 || number_of_finite_vertices(copy) == number_of_finite_vertices(tr));

    DTr moved = std::move(copy);
    CHECK(is_valid(moved) && is_delaunay(moved));
    CHECK(is_valid(copy) && copy.tds().number_of_vertices() == 1);  // moved-from: empty triangulation

    moved.clear();
    CHECK(dimension(moved) == -1 && is_valid(moved, true));
    CHECK((moved.tds().property_map<V, int>("v:color").has_value()));
    std::cout << "V=" << number_of_finite_vertices(tr) << " F=" << number_of_finite_faces(tr) << " large run ok\n";
  }

  // 5. finite ranges: the vertex range is a suffix, the face range a filter
  {
    DTr tr;
    for(int i = 0; i < 500; ++i) insert(Point{ int(rng() % 1000), int(rng() % 1000) }, tr);
    using V = DTr::vertex_descriptor;
    using F = DTr::face_descriptor;
    // the vertices of the graph: the vertex iterator of the data structure, no filter
    static_assert(std::is_same_v<boost::graph_traits<DTr>::vertex_iterator,
                                 boost::graph_traits<CGAL::Indexed_triangulation_data_structure_2>::vertex_iterator>);

    std::vector<V> brute_v, fast_v;
    for(V v : vertices(tr.tds())) if(!is_infinite(v, tr)) brute_v.push_back(v);
    for(V v : vertices(tr)) fast_v.push_back(v);
    CHECK(brute_v == fast_v && fast_v.size() == CGAL::number_of_finite_vertices(tr));
    CHECK(*vertices(tr.tds()).begin() == tr.infinite_vertex() && tr.infinite_vertex() == V(0));

    std::vector<F> brute_f, fast_f;
    for(F f : faces(tr.tds())) if(!is_infinite(f, tr)) brute_f.push_back(f);
    for(F f : faces(tr)) fast_f.push_back(f);
    CHECK(brute_f == fast_f && fast_f.size() == CGAL::number_of_finite_faces(tr));

    // garbage collection keeps the infinite vertex at index 0, even with a
    // removed slot in front of everything else
    V tmp = tr.tds().add_vertex();
    tr.tds().remove_vertex(tmp);
    tr.tds().collect_garbage();
    CHECK(is_valid(tr, true) && is_delaunay(tr, true));
    CHECK(*vertices(tr.tds()).begin() == V(0));

    // dimension -1, 0, 1: the vertex range is empty / skips index 0, no face
    DTr small;
    CHECK(vertices(small).empty() && faces(small).empty());
    insert(Point{ 1, 1 }, small);
    CHECK(vertices(small).size() == 1 && faces(small).empty() && CGAL::number_of_finite_faces(small) == 0);
    insert(Point{ 2, 2 }, small);
    insert(Point{ 3, 3 }, small);
    CHECK(vertices(small).size() == 3 && faces(small).empty() && CGAL::number_of_finite_faces(small) == 0);
    CHECK(std::distance(edges(small).begin(), edges(small).end()) == 2);   // dimension 1: edges only

    // the BGL circulation around a vertex of the graph view
    for(V v : vertices(tr)) {
      std::size_t n = 0;
      for(V w : CGAL::vertices_around_target(v, tr)) { CHECK(w != v && !is_infinite(w, tr)); ++n; }
      CHECK(n == degree(v, tr));
    }
    std::cout << "finite ranges ok\n";
  }

  std::cout << "all tests passed\n";
}
