#include <CGAL/Simple_cartesian.h>
#include <CGAL/Property_container.h>

#include <cstddef>
#include <iostream>
#include <vector>

using K = CGAL::Simple_cartesian<double>;
using Point = K::Point_2;
using Index = std::size_t;
using Container = CGAL::Property_container<Index>;

// prints the polygon by following the `next` indices from `start`
void print_polygon(const Container::Handle<Point>& point,
                   const Container::Handle<Index>& next,
                   Index start)
{
  Index v = start;
  do {
    std::cout << " " << v << ":(" << point[v] << ")";
    v = next[v];
  } while(v != start);
  std::cout << std::endl;
}

int main()
{
  // The vertices of a closed polygon. Each vertex stores its point and the
  // index of the next vertex, an index-valued property.
  Container vertices;
  Container::Handle<Point> point = vertices.add_property<Point>("v:point").value();
  Container::Handle<Index> next = vertices.add_property<Index>("v:next").value();

  const Index n = 8;
  for(Index k = 0; k < n; ++k) {
    Index v = vertices.emplace();
    point[v] = Point(double(k), double(k % 3));
    next[v] = (v + 1) % n;
  }
  print_polygon(point, next, 0);

  // Remove the vertices 2 and 5. Removal is lazy: the indices stay valid,
  // and the elements are only marked as removed.
  for(Index v : { Index(2), Index(5) }) {
    Index prev = (v + n - 1) % n;
    next[prev] = next[v];
    vertices.erase(v);
  }
  std::cout << "size: " << vertices.size()
            << ", num_indices: " << vertices.num_indices()
            << ", vertex 2 removed: " << std::boolalpha << vertices.is_removed(2) << std::endl;

  std::cout << "removed:";
  for(Index v : vertices.removed_indices())
    std::cout << " " << v;
  std::cout << std::endl;

  // A temporary property with a generated name, for example for a traversal.
  Container::Handle<bool> visited = vertices.add_property<bool>("", false).value();
  std::cout << "generated name: " << visited.name() << std::endl;
  for(Index v : vertices.indices())
    visited[v] = true;
  vertices.remove_property(visited);

  // Adding a vertex reuses the index of the last removed vertex, here 5.
  Index w = vertices.emplace();
  point[w] = Point(4.5, 2.);
  next[w] = next[4];
  next[4] = w;
  std::cout << "new vertex: " << w << std::endl;
  print_polygon(point, next, 0);

  // Garbage collection keeps the order of the vertices. The `next` indices are
  // not updated by the container: we do it with the map from old to new indices.
  std::vector<std::size_t> old_to_new = vertices.collect_garbage();
  for(Index v : vertices.indices())
    next[v] = old_to_new[next[v]];
  vertices.shrink_to_fit();

  std::cout << "after garbage collection, size: " << vertices.size()
            << ", num_indices: " << vertices.num_indices() << std::endl;
  print_polygon(point, next, 0);

  return 0;
}
