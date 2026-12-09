// The data structure and the triangulations as graphs of the BGL package.

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Indexed_triangulation_2.h>
#include <CGAL/Indexed_regular_triangulation_2.h>
#include <CGAL/Indexed_constrained_triangulation_plus_2.h>
#include <CGAL/Indexed_periodic_triangulation_2.h>
#include <CGAL/boost/graph/graph_concepts.h>
#include <CGAL/boost/graph/helpers.h>
#include <CGAL/boost/graph/iterator.h>
#include "test_itr_utilities.h"

// Other models of the graph concepts in the same translation unit: the free
// functions of the package are function templates on `Tr`, and must not take
// over the ones of the other models.
#include <CGAL/Surface_mesh.h>
#include <CGAL/Polyhedron_3.h>
#include <CGAL/boost/graph/graph_traits_Polyhedron_3.h>
#include <CGAL/Delaunay_triangulation_2.h>
#include <CGAL/boost/graph/graph_traits_Delaunay_triangulation_2.h>
#include <CGAL/boost/graph/generators.h>

#include <boost/concept/assert.hpp>
#include <boost/graph/kruskal_min_spanning_tree.hpp>
#include <boost/property_map/property_map.hpp>

#include <cmath>
#include <iostream>
#include <iterator>
#include <map>
#include <random>
#include <unordered_set>
#include <vector>

// Only predicates on input points: exact predicates suffice.
using K     = CGAL::Exact_predicates_inexact_constructions_kernel;
using Point = K::Point_2;
using TDS   = CGAL::Indexed_triangulation_data_structure_2;
using DT    = CGAL::Indexed_Delaunay_triangulation_2<K>;
using RT    = CGAL::Indexed_regular_triangulation_2<K>;
using CDT   = CGAL::Indexed_constrained_Delaunay_triangulation_2<K>;
using CDTP  = CGAL::Indexed_constrained_Delaunay_triangulation_plus_2<K>;
using PDT   = CGAL::Indexed_periodic_Delaunay_triangulation_2<K>;

template <class G>
void check_concepts()
{
  BOOST_CONCEPT_ASSERT((CGAL::concepts::FaceListGraph<G>));
  BOOST_CONCEPT_ASSERT((CGAL::concepts::HalfedgeListGraph<G>));
  BOOST_CONCEPT_ASSERT((boost::VertexListGraphConcept<G>));
  BOOST_CONCEPT_ASSERT((boost::EdgeListGraphConcept<G>));
  BOOST_CONCEPT_ASSERT((boost::IncidenceGraphConcept<G>));
  BOOST_CONCEPT_ASSERT((boost::BidirectionalGraphConcept<G>));
  BOOST_CONCEPT_ASSERT((boost::AdjacencyGraphConcept<G>));
}

template <class R>
std::size_t length(const R& r) { return std::size_t(std::distance(r.begin(), r.end())); }

// The index map of the tag is the one of the BGL helpers, and gives distinct
// indices smaller than the bound to the elements of the range.
template <class Tag, class Range, class G>
bool check_index_map(Tag tag, const Range& range, std::size_t bound, const G& g)
{
  static_assert(CGAL::graph_has_property<G, Tag>::value);
  const auto map = get(tag, g);
  std::vector<bool> seen(bound, false);
  for(auto x : range) {
    const std::size_t i = get(map, x);
    if(i >= bound || seen[i] || i != get(tag, g, x)) return false;
    seen[i] = true;
  }
  return true;
}

// The invariants of a halfedge graph, element by element, on top of
// CGAL::is_valid_polygon_mesh(). Returns the number of border halfedges.
template <class G>
std::size_t check_graph(const G& g)
{
  using GT = boost::graph_traits<G>;
  using V = typename GT::vertex_descriptor;
  using H = typename GT::halfedge_descriptor;
  using E = typename GT::edge_descriptor;
  using F = typename GT::face_descriptor;

  // num_*() are upper bounds of the indices, as in the BGL
  CHECK(check_index_map(boost::vertex_index, vertices(g), num_vertices(g), g));
  CHECK(check_index_map(boost::edge_index, edges(g), num_edges(g), g));
  CHECK(check_index_map(boost::halfedge_index, halfedges(g), num_halfedges(g), g));
  CHECK(check_index_map(boost::face_index, faces(g), num_faces(g), g));
  CHECK(length(halfedges(g)) == 2 * length(edges(g)));
  CHECK(CGAL::is_valid_polygon_mesh(g));
  CHECK(CGAL::is_triangle_mesh(g));

  std::unordered_set<E> es;
  std::size_t border = 0;
  for(H h : halfedges(g)) {
    CHECK(next(prev(h, g), g) == h && prev(next(h, g), g) == h);
    CHECK(opposite(opposite(h, g), g) == h && opposite(h, g) != h);
    CHECK(source(next(h, g), g) == target(h, g));
    CHECK(target(opposite(h, g), g) == source(h, g));
    CHECK(face(next(h, g), g) == face(h, g));
    const E e = edge(h, g);
    CHECK(halfedge(e, g) == h && e == edge(opposite(h, g), g));
    CHECK(source(e, g) == source(h, g) && target(e, g) == target(h, g));
    es.insert(e);
    if(CGAL::is_border(h, g)) {
      ++border;
      CHECK(face(h, g) == GT::null_face() && !CGAL::is_border(opposite(h, g), g));
    }
    const auto [h2, found] = halfedge(source(h, g), target(h, g), g);
    CHECK(found && h2 == h);
  }
  CHECK(es.size() == length(edges(g)));
  for(E e : edges(g)) CHECK(es.count(e) == 1);

  for(F f : faces(g)) {
    CHECK(face(halfedge(f, g), g) == f && degree(f, g) == 3);
    CHECK(length(CGAL::halfedges_around_face(halfedge(f, g), g)) == 3);
  }

  std::size_t sum = 0;
  for(V v : vertices(g)) {
    CHECK(target(halfedge(v, g), g) == v);
    std::size_t d = 0;
    for(H h : CGAL::halfedges_around_target(v, g)) { CHECK(target(h, g) == v); ++d; }
    CHECK(d == degree(v, g) && d == out_degree(v, g) && d == in_degree(v, g));
    CHECK(length(CGAL::vertices_around_target(v, g)) == d && length(adjacent_vertices(v, g)) == d);
    for(E e : out_edges(v, g)) { CHECK(source(e, g) == v && edge(v, target(e, g), g).second); }
    for(E e : in_edges(v, g))  CHECK(target(e, g) == v);
    CHECK(!edge(v, v, g).second);
    sum += d;
  }
  CHECK(sum == 2 * length(edges(g)));
  return border;
}

template <class T>
struct Edge_length
{
  using key_type = typename boost::graph_traits<T>::edge_descriptor;
  using value_type = double;
  using reference = double;
  using category = boost::readable_property_map_tag;
  const T* tr;
  friend double get(const Edge_length& w, key_type e)
  { return std::sqrt(CGAL::to_double(CGAL::squared_distance(point(source(e, *w.tr), *w.tr), point(target(e, *w.tr), *w.tr)))); }
};

// Euclidean minimum spanning tree with boost::kruskal_minimum_spanning_tree,
// run on the graph view, against a brute force Prim on the complete graph.
template <class T>
void check_emst(const T& tr)
{
  using V = typename boost::graph_traits<T>::vertex_descriptor;
  using E = typename boost::graph_traits<T>::edge_descriptor;

  const Edge_length<T> weight{ &tr };

  std::vector<E> tree;
  // the vertex index map of the triangulation, with gaps, is the default one
  boost::kruskal_minimum_spanning_tree(tr, std::back_inserter(tree), boost::weight_map(weight));
  CHECK(tree.size() + 1 == length(vertices(tr)));
  double total = 0;
  for(E e : tree) total += get(weight, e);

  std::vector<Point> pts;
  for(V v : vertices(tr)) pts.push_back(point(v, tr));
  std::vector<double> dist(pts.size(), 1e300);
  std::vector<bool> in(pts.size(), false);
  dist[0] = 0;
  double prim = 0;
  for(std::size_t k = 0; k < pts.size(); ++k) {
    std::size_t best = pts.size();
    for(std::size_t i = 0; i < pts.size(); ++i) if(!in[i] && (best == pts.size() || dist[i] < dist[best])) best = i;
    in[best] = true;
    prim += dist[best];
    for(std::size_t i = 0; i < pts.size(); ++i)
      if(!in[i]) dist[i] = (std::min)(dist[i], std::sqrt(CGAL::to_double(CGAL::squared_distance(pts[best], pts[i]))));
  }
  CHECK(std::abs(total - prim) <= 1e-9 * (1 + prim));
}

// Generic code on any model: the calls must resolve to the functions of `G`.
template <class G>
std::size_t use_bgl(const G& g, bool incidence = true)
{
  std::size_t n = 0;
  for(auto v : vertices(g)) {
    CHECK(get(get(CGAL::vertex_point, g), v) == get(get(CGAL::vertex_point, g), v));
    // main's Triangulation_2 adapter reaches infinite edges around hull vertices
    if(!incidence) continue;
    n += degree(v, g);
    for(auto e : out_edges(v, g)) { CHECK(source(e, g) == v); CHECK(edge(v, target(e, g), g).second); }
    for(auto w : CGAL::vertices_around_target(v, g)) CHECK(halfedge(w, v, g).second);
  }
  for(auto h : halfedges(g))
    CHECK(target(opposite(h, g), g) == source(h, g) && next(prev(h, g), g) == h);
  for(auto f : faces(g)) { CHECK(face(halfedge(f, g), g) == f); ++n; }
  CHECK(CGAL::is_valid_polygon_mesh(g));
  return n;
}

int main()
{
  // other models next to ours
  {
    CGAL::Surface_mesh<Point> sm;
    CGAL::make_tetrahedron(Point(0, 0), Point(1, 0), Point(0, 1), Point(1, 1), sm);
    CHECK(use_bgl(sm) == 12 + 4);
    CGAL::Polyhedron_3<CGAL::Simple_cartesian<double>> poly;
    using P3 = CGAL::Simple_cartesian<double>::Point_3;
    CGAL::make_tetrahedron(P3(0, 0, 0), P3(1, 0, 0), P3(0, 1, 0), P3(0, 0, 1), poly);
    CHECK(use_bgl(poly) == 12 + 4);
    CGAL::Delaunay_triangulation_2<K> old_dt;
    DT dt;
    for(const Point& p : { Point(0, 0), Point(4, 0), Point(0, 4), Point(4, 4), Point(1, 2) }) {
      old_dt.insert(p);
      insert(p, dt);
    }
    CHECK(use_bgl(old_dt, false) == use_bgl(dt, false));
    CHECK(use_bgl(dt) > use_bgl(dt, false));
    std::cout << "other models ok\n";
  }

  check_concepts<TDS>();
  check_concepts<DT>();
  check_concepts<RT>();
  check_concepts<CDT>();
  check_concepts<CDTP>();
  check_concepts<PDT>();

  std::mt19937 rng(11);

  // The data structure: a closed surface, the infinite elements included.
  {
    DT dt;
    for(int i = 0; i < 300; ++i) insert(Point(int(rng() % 1000), int(rng() % 1000)), dt);
    CHECK(check_graph(dt.tds()) == 0);
    CHECK(CGAL::is_closed(dt.tds()));
    CHECK(dt.tds().number_of_vertices() == length(vertices(dt)) + 1);
    // the halfedge descriptor is the face layer's (f, i)
    for(auto h : halfedges(dt.tds()))
      CHECK(source(h, dt.tds()) == vertex(h.face(), CGAL::ccw(h.index()), dt) &&
            target(h, dt.tds()) == vertex(h.face(), CGAL::cw(h.index()), dt) &&
            opposite(h, dt.tds()).face() == neighbor(h.face(), h.index(), dt));
    std::cout << "data structure ok\n";
  }

  // Delaunay: the finite part, with a border along the convex hull.
  for(int t = 0; t < 20; ++t) {
    DT dt;
    const int n = 3 + int(rng() % 200), range = (t % 2) ? 10 : 1000;
    for(int i = 0; i < n; ++i) insert(Point(int(rng() % range), int(rng() % range)), dt);
    if(dimension(dt) < 2) continue;
    const std::size_t border = check_graph(dt);
    CHECK(!CGAL::is_closed(dt) && border > 0);
    // the border is the convex hull: as many halfedges as infinite faces
    CHECK(border == dt.tds().number_of_faces() - CGAL::number_of_finite_faces(dt));
    // one border cycle
    const auto h0 = *std::find_if(halfedges(dt).begin(), halfedges(dt).end(),
                                  [&](auto h) { return CGAL::is_border(h, dt); });
    std::size_t cycle = 0;
    for(auto h : CGAL::halfedges_around_face(h0, dt)) { CHECK(CGAL::is_border(h, dt)); ++cycle; }
    CHECK(cycle == border);
    // the vertex point map
    for(auto v : vertices(dt)) CHECK(get(get(CGAL::vertex_point, dt), v) == point(v, dt));
    check_emst(dt);
  }
  std::cout << "Delaunay ok\n";

  // Regular: hidden vertices are not vertices of the graph.
  {
    RT rt;
    for(int i = 0; i < 300; ++i)
      insert(K::Weighted_point_2(Point(int(rng() % 100), int(rng() % 100)), int(rng() % 400)), rt);
    CHECK(CGAL::number_of_finite_vertices(rt) + length(hidden_vertices(rt)) + 1 == rt.tds().number_of_vertices());
    check_graph(rt);
    for(auto v : vertices(rt)) CHECK(!is_hidden(v, rt));
    std::cout << "regular ok\n";
  }

  // Periodic: a closed surface, a torus.
  {
    PDT pt;
    for(int i = 0; i < 200; ++i) insert(Point(int(rng() % 1000) / 1000., int(rng() % 1000) / 1000.), pt);
    CHECK(check_graph(pt) == 0);
    CHECK(CGAL::is_closed(pt));
    CHECK(int(length(vertices(pt))) - int(length(edges(pt))) + int(length(faces(pt))) == 0);
    std::cout << "periodic ok\n";
  }

  // Dimension 1: vertices and edges only.
  {
    CDT cdt;
    insert_constraint(Point(0, 0), Point(10, 0), cdt);
    insert(Point(4, 0), cdt);
    insert(Point(20, 0), cdt);
    CHECK(dimension(cdt) == 1);
    CHECK(length(vertices(cdt)) == 4 && length(edges(cdt)) == 3);
    CHECK(length(halfedges(cdt)) == 0 && length(faces(cdt)) == 0);
    CHECK(check_index_map(boost::edge_index, edges(cdt), num_edges(cdt), cdt));
    std::size_t nc = 0;
    for(auto e : edges(cdt)) {
      CHECK(!is_infinite(source(e, cdt), cdt) && !is_infinite(target(e, cdt), cdt));
      const bool c = is_constrained(e, cdt);
      CHECK(c == (CGAL::to_double(point(source(e, cdt), cdt).x()) <= 10 &&
                  CGAL::to_double(point(target(e, cdt), cdt).x()) <= 10));
      nc += c ? 1 : 0;
    }
    CHECK(nc == 2 && constrained_edges(cdt).size() == 2);
    std::cout << "dimension 1 ok\n";
  }

  // Constrained: the edge constraint flags, as a function and as a property map.
  {
    CDT cdt;
    for(int i = 0; i < 100; ++i) insert(Point(int(rng() % 100), int(rng() % 100)), cdt);
    insert_constraint(Point(0, 0), Point(100, 100), cdt);
    insert_constraint(Point(0, 100), Point(40, 60), cdt);
    check_graph(cdt);
    const auto ecm = constrained_edge_map(cdt);
    std::size_t nc = 0;
    for(auto e : edges(cdt)) {
      CHECK(get(ecm, e) == is_constrained(e, cdt));
      CHECK(is_constrained(e, cdt) == is_constrained(edge(opposite(halfedge(e, cdt), cdt), cdt), cdt));
      nc += get(ecm, e) ? 1 : 0;
    }
    CHECK(nc == constrained_edges(cdt).size() && nc >= 2);
    for(auto v : vertices(cdt)) {
      std::size_t inc = 0;
      for(auto e : out_edges(v, cdt)) inc += is_constrained(e, cdt) ? 1 : 0;
      CHECK(inc == incident_constrained_edges(v, cdt).size());
      CHECK((inc > 0) == are_there_incident_constraints(v, cdt));
    }
    // removing a constrained edge given as an edge descriptor
    const auto e = *constrained_edges(cdt).begin();
    remove_constrained_edge(e, cdt);
    CHECK(constrained_edges(cdt).size() == nc - 1);
    CHECK(is_valid(cdt, true) && is_delaunay(cdt, true));

    CDTP cdtp;
    for(int i = 0; i < 50; ++i) insert(Point(int(rng() % 100), int(rng() % 100)), cdtp);
    const std::vector<Point> poly{ Point(0, 0), Point(50, 70), Point(100, 0) };
    insert_polyline_constraint(poly.begin(), poly.end(), cdtp);
    check_graph(cdtp);
    // a subconstraint is an edge of the graph
    for(const auto& [va, vb] : subconstraints(cdtp)) {
      const auto [e2, found] = edge(va, vb, cdtp);
      CHECK(found && is_constrained(e2, cdtp));
    }
    std::cout << "constrained ok\n";
  }

  std::cout << "all tests passed\n";
}
