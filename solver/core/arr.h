// Array that is zero on creation without its pages being touched, and that can stand for memory owned by someone else.
// The host of a GPU run needs both: most of its work arrays are never used, and state and geometry are the GPU's own buffers.
#pragma once
#include <cstring>
#include <new>
#include <sys/mman.h>
#include <type_traits>
#include <utility>
#include <vector>

template <class T> class Arr {
  static_assert(std::is_trivially_copyable_v<T>);
  T* p = nullptr; size_t n = 0; bool own = false;
 public:
  Arr() = default;
  Arr(const Arr& o) { *this = o; }
  Arr(Arr&& o) noexcept { std::swap(p, o.p); std::swap(n, o.n); std::swap(own, o.own); }
  ~Arr() { release(); }
  Arr& operator=(const Arr& o) { if (this != &o) copy(o.p, o.n); return *this; }
  Arr& operator=(const std::vector<T>& o) { copy(o.data(), o.size()); return *this; }
  operator std::vector<T>() const { return std::vector<T>(p, p + n); }
  void copy(const T* q, size_t m) { if (m != n) zeros(m); if (m) memcpy(static_cast<void*>(p), q, m * sizeof(T)); }   // into the present memory
  void zeros(size_t m) {
    release();
    if (m) {                           // straight from the system: calloc may hand out used memory, which it must then clear
      void* a = mmap(nullptr, m * sizeof(T), PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANON, -1, 0);
      if (a == MAP_FAILED) throw std::bad_alloc();
      p = static_cast<T*>(a);
    }
    n = m; own = true;
  }
  void assign(size_t m, T v) { zeros(m); for (size_t i = 0; i < m; i++) p[i] = v; }
  void borrow(T* q, size_t m) { release(); p = q; n = m; }
  void borrow(T* q) { borrow(q, n); }      // same length; the caller has put the values there
  void release() { if (own && p) munmap(p, n * sizeof(T)); p = nullptr; n = 0; own = false; }
  T& operator[](size_t i) { return p[i]; }
  const T& operator[](size_t i) const { return p[i]; }
  T* data() { return p; } const T* data() const { return p; }
  size_t size() const { return n; } bool empty() const { return n == 0; }
  T* begin() { return p; } T* end() { return p + n; }
  const T* begin() const { return p; } const T* end() const { return p + n; }
};
