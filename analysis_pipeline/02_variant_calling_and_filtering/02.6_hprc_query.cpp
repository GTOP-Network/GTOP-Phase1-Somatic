// Shared-map, multi-k-mer Jellyfish query. Each thread owns its binary_query
// because Jellyfish's query object contains a mutable intermediate key.
#include <jellyfish/file_header.hpp>
#include <jellyfish/jellyfish.hpp>
#include <jellyfish/mapped_file.hpp>
#include <algorithm>
#include <atomic>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <mutex>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

static void little64(std::ostream& stream, uint64_t value) {
  for (unsigned n = 0; n < 8; ++n) stream.put(static_cast<char>((value >> (8*n)) & 255));
}

int main(int argc, char** argv) {
  try {
    if (argc == 2 && std::string(argv[1]) == "--version") {
      std::cout << "hprc-query 1.0.0\n"; return 0;
    }
    if (argc != 5) throw std::runtime_error("Usage: hprc-query DATABASE KMERS.txt COUNTS.bin THREADS");
    const unsigned threads = static_cast<unsigned>(std::stoul(argv[4]));
    if (!threads || threads > 1024) throw std::runtime_error("Invalid thread count");
    std::ifstream database(argv[1], std::ios::binary);
    jellyfish::file_header header(database);
    if (!database.good() || header.key_len() != 62 || header.counter_len() < 1 || header.counter_len() > 8 || header.size() < 1 || !header.canonical() || header.format() != "binary/sorted")
      throw std::runtime_error("Expected a canonical, binary/sorted 31-mer Jellyfish database");
    jellyfish::mer_dna::k(31);  // Initialize the shared k before launching any threads.
    std::ifstream input(argv[2]);
    if (!input.good()) throw std::runtime_error("Cannot open query k-mers");
    std::vector<std::string> kmers;
    std::string sequence;
    while (std::getline(input, sequence)) {
      if (sequence.size() != 31 || sequence.find_first_not_of("ACGT") != std::string::npos)
        throw std::runtime_error("Each query line must contain one ACGT-only 31-mer");
      if (!kmers.empty() && sequence <= kmers.back())
        throw std::runtime_error("Query k-mers must be unique and sorted");
      kmers.push_back(sequence);
    }
    if (!input.eof()) throw std::runtime_error("Error reading k-mers");
    jellyfish::mapped_file mapping(argv[1]); // One read-only mmap shared by every thread.
    if (mapping.length() < header.offset()) throw std::runtime_error("Truncated database");
    const auto matrix = header.matrix();
    const auto key_bits = header.key_len();
    const auto value_bytes = header.counter_len();
    const auto mask = header.size()-1;
    const auto offset = header.offset();
    std::vector<uint64_t> values(kmers.size(), 0);
    std::atomic<size_t> next(0);
    std::atomic<bool> failed(false);
    std::exception_ptr error;
    std::mutex error_mutex;
    const size_t block = 1024;
    const unsigned actual = static_cast<unsigned>(mapping.length() == header.offset() ? 0 : std::min<size_t>(threads, kmers.size()));
    std::vector<std::thread> pool;
    for (unsigned tid = 0; tid < actual; ++tid) {
      pool.emplace_back([&]() {
        try {
          binary_query lookup(mapping.base() + offset, key_bits,
            value_bytes, matrix, mask, mapping.length()-offset);
          jellyfish::mer_dna key;
          while (!failed.load()) {
            const size_t begin = next.fetch_add(block);
            if (begin >= kmers.size()) break;
            const size_t end = std::min(begin + block, kmers.size());
            for (size_t i = begin; i < end; ++i) {
              key = kmers[i].c_str(); key.canonicalize();
              values[i] = lookup.check(key);
            }
          }
        } catch (...) {
          failed.store(true);
          std::lock_guard<std::mutex> lock(error_mutex);
          if (!error) error = std::current_exception();
        }
      });
    }
    for (auto& thread : pool) thread.join();
    if (error) std::rethrow_exception(error);
    std::ofstream output(argv[3], std::ios::binary | std::ios::trunc);
    if (!output.good()) throw std::runtime_error("Cannot open count output");
    output.write("HPRCQ001", 8); little64(output, kmers.size());
    for (uint64_t value : values) little64(output, value);
    output.flush();
    if (!output.good()) throw std::runtime_error("Failed writing complete count output");
    std::cerr << "queried=" << kmers.size() << " threads=" << actual << " shared_mmaps=1\n";
    return 0;
  } catch (const std::exception& error) {
    std::cerr << "hprc-query: " << error.what() << '\n'; return 1;
  }
}
