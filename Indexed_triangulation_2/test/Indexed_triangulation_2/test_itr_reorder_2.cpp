// reorder(tr): the same triangulation, with its vertices in Hilbert order and
// its faces sorted by their smallest vertex; collect_garbage(tr): the same,
// keeping the order. The properties and the data of the variants follow
// their elements, and the triangulation can be modified afterwards.

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Indexed_triangulation_2.h>
#include <CGAL/Indexed_regular_triangulation_2.h>
#include <CGAL/Indexed_constrained_triangulation_2.h>
#include <CGAL/Indexed_constrained_triangulation_plus_2.h>
#include <CGAL/Indexed_periodic_triangulation_2.h>
#include "test_itr_utilities.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <map>
#include <random>
#include <set>
#include <vector>

// Integer coordinates: exact predicates suffice.
using K      = CGAL::Exact_predicates_inexact_constructions_kernel;
using Point  = K::Point_2;
using WPoint = K::Weighted_point_2;

using Key      = std::array<double, 3>;   // x, y, weight
using Face_key = std::array<Key, 3>;
const Key infinite_key{ 1e300, 1e300, 1e300 }, null_key{ -1e300, -1e300, -1e300 };

template <class Tr>
Key key(const typename Tr::Point& p, const Tr&)
{
  if constexpr(std::is_same_v<typename Tr::Point, Point>) return { p.x(), p.y(), 0 };
  else return { p.x(), p.y(), p.weight() };
}

template <class Tr>
Key key(typename Tr::vertex_descriptor v, const Tr& tr)
{ return CGAL::is_infinite(v, tr) ? infinite_key : key(point(v, tr), tr); }

// the points of the face, in the frame of the face, in the order of its vertices
template <class Tr>
Face_key face_key(typename Tr::face_descriptor f, const Tr& tr)
{
  Face_key k;
  for(int i = 0; i < 3; ++i) {
    const auto v = vertex(f, i, tr.tds());
    k[i] = v == Tr::null_vertex() ? null_key
         : CGAL::is_infinite(v, tr) ? infinite_key : key(point(f, i, tr), tr);
  }
  return k;
}

template <class Tr>
std::multiset<Face_key> face_keys(const Tr& tr)
{
  std::multiset<Face_key> res;
  for(auto f : faces(tr.tds())) res.insert(face_key(f, tr));
  return res;
}

template <class Tr>
std::multiset<Key> vertex_keys(const Tr& tr)
{
  std::multiset<Key> res;
  for(auto v : vertices(tr.tds())) res.insert(key(v, tr));
  return res;
}

template <class Tr>
double path_length(const Tr& tr)
{
  double len = 0;
  bool first = true;
  Point prev;
  for(auto v : vertices(tr.tds())) {
    if(CGAL::is_infinite(v, tr)) continue;
    const Point p = tr.geom_traits().construct_point_2_object()(point(v, tr));
    if(!first) len += std::sqrt(CGAL::to_double(CGAL::squared_distance(prev, p)));
    prev = p;
    first = false;
  }
  return len;
}

std::vector<Point> random_points(std::mt19937& rng, int n, int range)
{
  std::vector<Point> pts;
  for(int i = 0; i < n; ++i) pts.push_back(Point(int(rng() % range), int(rng() % range)));
  return pts;
}

// Reorders tr (or collects its garbage), and checks what does not depend on
// the variant: the same vertices and faces, the user properties following
// their elements, the layout, and the infinite vertex at index 0.
template <class Tr>
void reorder_and_check(Tr& tr, bool garbage_only = false)
{
  using V = typename Tr::vertex_descriptor;
  using F = typename Tr::face_descriptor;
  auto& tds = tr.tds();
  const int dim = tr.tds().dimension();
  const auto vkeys = vertex_keys(tr);
  const auto fkeys = face_keys(tr);

  // user properties: the key of each element, by a label
  auto vlabel = tds.template add_property_map<V, int>("v:label", -1).first;
  auto flabel = tds.template add_property_map<F, int>("f:label", -1).first;
  std::vector<Key> vk;
  std::vector<Face_key> fk;
  for(V v : vertices(tds)) { vlabel[v] = int(vk.size()); vk.push_back(key(v, tr)); }
  for(F f : faces(tds)) { flabel[f] = int(fk.size()); fk.push_back(face_key(f, tr)); }

  if(garbage_only) CGAL::collect_garbage(tr);
  else CGAL::reorder(tr);

  CHECK(!tds.has_garbage());
  CHECK(tds.template capacity<V>() == tds.number_of_vertices());
  CHECK(tds.template capacity<F>() == tds.number_of_faces());
  CHECK(tds.dimension() == dim);
  CHECK(vertex_keys(tr) == vkeys);
  CHECK(face_keys(tr) == fkeys);
  for(V v : vertices(tds)) CHECK(vk[vlabel[v]] == key(v, tr));
  for(F f : faces(tds)) CHECK(fk[flabel[f]] == face_key(f, tr));
  if constexpr(Tr::Space_type::has_infinite_vertex) {
    CHECK(tr.infinite_vertex() == V(0));
    CHECK(vlabel[V(0)] >= 0 && vk[vlabel[V(0)]] == infinite_key);
  }
  if(garbage_only) {
    // the relative order is kept
    int lv = -1, lf = -1;
    for(V v : vertices(tds)) { CHECK(vlabel[v] > lv); lv = vlabel[v]; }
    for(F f : faces(tds)) { CHECK(flabel[f] > lf); lf = flabel[f]; }
  } else {
  // faces sorted by their smallest finite vertex
  std::size_t last = 0;
  for(F f : faces(tds)) {
    std::size_t m = std::size_t(-1);
    for(int i = 0; i < 3; ++i) {
      const V v = vertex(f, i, tds);
      if(v != V() && !CGAL::is_infinite(v, tr)) m = (std::min)(m, std::size_t(v));
    }
    CHECK(m >= last);
    last = m;
  }
  }
  CHECK(tds.remove_property_map(vlabel) && tds.remove_property_map(flabel));
  CHECK(is_valid(tr, true));
}

int main()
{
  std::mt19937 rng(17);

  // Delaunay, inserted one by one in random order, with removals: the
  // vertices end up along a space-filling curve.
  {
    using DT = CGAL::Indexed_Delaunay_triangulation_2<K>;
    DT dt;
    const std::vector<Point> pts = random_points(rng, 20000, 100000);
    for(const Point& p : pts) insert(p, dt);
    std::vector<DT::vertex_descriptor> vs(vertices(dt).begin(), vertices(dt).end());
    std::shuffle(vs.begin(), vs.end(), rng);
    std::set<Point> removed;
    for(std::size_t i = 0; i < 2000; ++i) { removed.insert(point(vs[i], dt)); remove(vs[i], dt); }
    CHECK(dt.tds().has_garbage());
    { DT g = dt; reorder_and_check(g, true); CHECK(is_delaunay(g, true)); }

    const double before = path_length(dt);
    reorder_and_check(dt);
    const double after = path_length(dt);
    std::cout << "Delaunay: path through the vertices " << before << " before, " << after << " after\n";
    CHECK(after < before / 10);
    CHECK(is_delaunay(dt, true));
    for(const Point& p : pts)
      CHECK((locate(p, dt).type == CGAL::Locate_type::VERTEX) == (removed.count(p) == 0));

    // modified afterwards, and reordered again
    for(const Point& p : random_points(rng, 2000, 100000)) insert(p, dt);
    for(std::size_t i = 0; i < 100; ++i) remove(*std::next(CGAL::vertices(dt).begin(), rng() % 1000), dt);
    CHECK(is_valid(dt, true) && is_delaunay(dt, true));
    reorder_and_check(dt);
    reorder_and_check(dt);   // a second time: nothing moves
    CHECK(is_delaunay(dt, true));
  }

  // Low dimensions
  {
    using DT = CGAL::Indexed_Delaunay_triangulation_2<K>;
    DT dt;
    reorder_and_check(dt);                                         // -1
    insert(Point(3, 3), dt); reorder_and_check(dt);                // 0
    insert(Point(1, 1), dt); insert(Point(2, 2), dt);
    insert(Point(0, 0), dt); reorder_and_check(dt);                // 1
    CHECK(dt.tds().dimension() == 1);
    insert(Point(0, 5), dt); reorder_and_check(dt);                // 2
    CHECK(is_delaunay(dt, true));
    std::cout << "low dimensions ok\n";
  }

  // Regular: the hidden vertices and their faces follow.
  {
    using RT = CGAL::Indexed_regular_triangulation_2<K>;
    RT rt;
    for(const Point& p : random_points(rng, 5000, 1000)) insert(WPoint(p, int(rng() % 20000)), rt);
    std::vector<RT::vertex_descriptor> vs(vertices(rt).begin(), vertices(rt).end());
    std::shuffle(vs.begin(), vs.end(), rng);
    for(std::size_t i = 0; i < vs.size() / 4; ++i) remove(vs[i], rt);
    auto hiding_of = [](const RT& t) {
      std::map<Key, Face_key> res;
      for(auto v : hidden_vertices(t)) res[key(v, t)] = face_key(hiding_face(v, t), t);
      return res;
    };
    const std::map<Key, Face_key> hiding = hiding_of(rt);
    // removals, then insertions, after a garbage collection: the hidden lists
    // must have been renumbered (tr.tds().collect_garbage() alone breaks them)
    auto modify = [&rng](RT& t) {
      std::vector<RT::vertex_descriptor> ws(vertices(t).begin(), vertices(t).end());
      std::shuffle(ws.begin(), ws.end(), rng);
      for(std::size_t i = 0; i < ws.size() / 4; ++i) remove(ws[i], t);
      for(const Point& p : random_points(rng, 500, 1000)) insert(WPoint(p, int(rng() % 20000)), t);
      CHECK(is_valid(t, true) && is_regular(t, true));
    };
    {
      RT g = rt;
      CHECK(g.tds().has_garbage());
      reorder_and_check(g, true);
      CHECK(is_regular(g, true) && hiding_of(g) == hiding);
      modify(g);
    }
    std::cout << "regular: " << CGAL::number_of_finite_vertices(rt) << " vertices, " << hiding.size() << " hidden ones\n";
    CHECK(hiding.size() > 100);

    reorder_and_check(rt);
    CHECK(is_regular(rt, true) && hiding_of(rt) == hiding);
    modify(rt);   // removals reinsert the hidden vertices of the faces around
    reorder_and_check(rt);
    CHECK(is_regular(rt, true));
  }

  // Constrained Delaunay: the constrained edges follow (a face property).
  {
    using CDT = CGAL::Indexed_constrained_Delaunay_triangulation_2<K>;
    CDT cdt;
    const std::vector<Point> pts = random_points(rng, 5000, 1001);
    for(const Point& p : pts) insert(p, cdt);
    insert_constraint(Point(0, 0), Point(1000, 1000), cdt);
    insert_constraint(Point(0, 1000), Point(400, 600), cdt);
    for(int i = 0; i < 300; ++i) {
      const auto v = *std::next(CGAL::vertices(cdt).begin(), rng() % 3000);
      if(incident_constrained_edges(v, cdt).empty()) remove(v, cdt);
    }
    auto constrained = [&cdt] {
      std::set<std::pair<Point, Point>> res;
      for(auto e : constrained_edges(cdt)) {
        const Point a = point(source(e, cdt), cdt), b = point(target(e, cdt), cdt);
        res.insert((std::min)(a, b) == a ? std::make_pair(a, b) : std::make_pair(b, a));
      }
      return res;
    };
    const auto before = constrained();
    CHECK(cdt.tds().has_garbage());
    { CDT g = cdt; reorder_and_check(g, true); CHECK(constrained_edges(g).size() == before.size() && is_delaunay(g, true)); }
    reorder_and_check(cdt);
    CHECK(constrained() == before && is_delaunay(cdt, true));
    insert_constraint(Point(600, 0), Point(1000, 300), cdt);   // crossing nothing
    for(const Point& p : random_points(rng, 500, 1001)) insert(p, cdt);
    CHECK(is_valid(cdt, true) && is_delaunay(cdt, true));
    std::cout << "constrained Delaunay ok\n";
  }

  // Constraint hierarchy: the vertices of the constraints follow.
  {
    using CDTP = CGAL::Indexed_constrained_Delaunay_triangulation_plus_2<K>;
    CDTP tr;
    for(const Point& p : random_points(rng, 2000, 1001)) insert(p, tr);
    std::vector<CGAL::Constraint_id> ids;
    // polylines in disjoint horizontal bands: no intersection
    for(int c = 0; c < 20; ++c) {
      const int y = 20 + 40 * c;
      int x[4];
      for(int& xi : x) xi = int(rng() % 1001);
      std::sort(x, x + 4);
      if(x[0] == x[3]) ++x[3];
      std::vector<Point> poly;
      if(c % 3 == 0) poly = { Point(x[0], y), Point(x[3], y), Point(x[3], y + 5), Point(x[0], y + 5) };   // closed: a rectangle
      else for(int i = 0; i < 4; ++i) if(poly.empty() || x[i] != poly.back().x()) poly.push_back(Point(x[i], y + int(rng() % 6)));
      ids.push_back(insert_polyline_constraint(poly.begin(), poly.end(), tr, c % 3 == 0));
    }
    ids.push_back(insert_constraint(Point(0, 510), Point(1000, 510), tr));
    for(int i = 0; i < 200; ++i) {
      const auto v = *std::next(CGAL::vertices(tr).begin(), rng() % 1000);
      if(incident_constrained_edges(v, tr).empty()) remove(v, tr);
    }
    auto constraint_points = [&ids](const CDTP& tr) {
      std::vector<std::vector<Point>> res;
      for(auto id : ids) {
        res.emplace_back();
        for(auto v : vertices_in_constraint(id, tr)) res.back().push_back(point(v, tr));
      }
      return res;
    };
    const auto before = constraint_points(tr);
    // an edge split looks the subconstraint up by its vertices
    auto modify = [&ids](CDTP& t) {
      const auto on = insert(Point(501, 510), t);
      const auto vs = vertices_in_constraint(ids.back(), t);
      CHECK(std::find(vs.begin(), vs.end(), on) != vs.end());
      CHECK(is_valid(t, true));
      for(auto id : ids) { remove_constraint(id, t); CHECK(is_valid(t, true)); }
      CHECK(constrained_edges(t).empty());
    };
    CHECK(tr.tds().has_garbage());
    {
      CDTP g = tr;
      reorder_and_check(g, true);
      CHECK(constraint_points(g) == before);
      modify(g);
    }
    reorder_and_check(tr);
    CHECK(constraint_points(tr) == before);
    modify(tr);
    std::cout << "constraint hierarchy ok\n";
  }

  // Periodic: the offsets of the faces follow (a face property).
  {
    using PT = CGAL::Indexed_periodic_Delaunay_triangulation_2<K>;
    std::uniform_real_distribution<double> u(0, 1);
    std::vector<Point> pts;
    for(int i = 0; i < 3000; ++i) pts.push_back(Point(u(rng), u(rng)));
    PT pt;
    for(const Point& p : pts) insert(p, pt);
    const double before = path_length(pt);
    reorder_and_check(pt);
    CHECK(path_length(pt) < before / 10);
    CHECK(is_delaunay(pt, true));
    for(const Point& p : pts) CHECK(locate(p, pt).type == CGAL::Locate_type::VERTEX);
    for(int i = 0; i < 300; ++i) insert(Point(u(rng), u(rng)), pt);
    CHECK(is_valid(pt, true) && is_delaunay(pt, true));
    std::cout << "periodic ok\n";
  }

  std::cout << "all tests passed\n";
}
