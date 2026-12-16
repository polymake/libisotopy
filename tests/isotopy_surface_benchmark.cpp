#include "surface_fixtures.h"

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

namespace {

constexpr int kPoolSize = 64;

struct Case {
  const char* name;
  int half_degree;
  int scale;
  int percent_positive;
  long iterations;
};

constexpr Case kCases[] = {
  {"uniform_d4", 4, 1, 50, 200000},
  {"uniform_d7", 7, 1, 50, 28000},
  {"uniform_d12", 12, 1, 50, 6000},
  {"uniform_d16", 16, 1, 50, 2500},
  {"bubbles_d8", 4, 2, 85, 65000},
  {"bubbles_d16", 8, 2, 85, 10000},
};

void run(const Case& c, double scale_iterations) {
  int delta = c.half_degree * c.scale;
  auto tets = alcove_triangulation(c.half_degree, c.scale);
  std::mt19937 rng(20261216);
  std::vector<std::vector<bool>> pool;
  for (int i = 0; i < kPoolSize; ++i) pool.push_back(random_signs(delta, rng, c.percent_positive));

  long iterations = std::max(1L, static_cast<long>(static_cast<double>(c.iterations) * scale_iterations));
  long checksum = 0;
  auto start = std::chrono::steady_clock::now();
  for (long i = 0; i < iterations; ++i) {
    Isotopy::Surface s(delta, pool[static_cast<size_t>(i % kPoolSize)], tets);
    checksum += s.b0 * 1000 + s.region_count * 10 + (s.root_region == -1);
  }
  double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();

  std::printf("%-12s delta=%-2d tets=%-5zu iterations=%-7ld seconds=%7.2f us_per_surface=%9.1f checksum=%ld\n",
              c.name, delta, tets.size(), iterations, seconds, 1e6 * seconds / static_cast<double>(iterations), checksum);
  std::printf("METRIC surface_%s %.1f\n", c.name, static_cast<double>(iterations) / seconds);
  std::fflush(stdout);
}

}

int main(int argc, char* argv[]) {
  std::string which = argc > 1 ? argv[1] : "all";
  double scale_iterations = argc > 2 ? std::atof(argv[2]) : 1.0;
  std::printf("PURPOSE: Isotopy::Surface construction throughput on fixed seeded workloads\n");
  std::printf("WATCH: us_per_surface per case; checksum must not change under an optimisation\n");
  std::printf("USAGE: %s [all|<case>] [iteration scale]\n", argv[0]);
  bool found = false;
  for (const auto& c : kCases) {
    if (which != "all" && which != c.name) continue;
    found = true;
    run(c, scale_iterations);
  }
  if (!found) {
    std::fprintf(stderr, "unknown case %s, cases:", which.c_str());
    for (const auto& c : kCases) std::fprintf(stderr, " %s", c.name);
    std::fprintf(stderr, "\n");
    return 1;
  }
  return 0;
}
