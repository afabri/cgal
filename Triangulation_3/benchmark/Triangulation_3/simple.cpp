//#define CGAL_PROFILE
//#define CGAL_USE_SSE2_FABS
//#define CGAL_USE_SSE2_MAX
//#define CGAL_MSVC_USE_STD_FABS  // use this one with precise

// #define CGAL_TDS3_BRANCHLESS_INDEX

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>


#include <CGAL/Delaunay_triangulation_3.h>


#include <CGAL/Timer.h>
#include <iostream>
#include <string>
#include <fstream>
#include <benchmark/benchmark.h>

typedef CGAL::Exact_predicates_inexact_constructions_kernel  K;
typedef CGAL::Delaunay_triangulation_3<K>                    DT;
typedef DT::Point                                            Point_3;
typedef CGAL::Timer                                          Timer;

std::vector<Point_3> points;


void run(benchmark::State& state)
{
  for(auto _ : state) {
    DT dt(points.begin(), points.end());
  }
}


BENCHMARK(run)->Unit(benchmark::kMillisecond);;

int main(int argc, char* argv[])
{
  benchmark::Initialize(&argc, argv);

  const std::filesystem::path filename = (argc > 1) ? argv[1] : CGAL::data_file_path("points_3/ocean_r.xyz");
  std::ifstream in(filename.c_str());

  Point_3 p, q;

  while(in >> p ){
    points.push_back(p);
  }

  std::cout << points.size() << " points read\n";

  benchmark::RunSpecifiedBenchmarks();
}
