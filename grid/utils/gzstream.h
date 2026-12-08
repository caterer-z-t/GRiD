// gzstream.h -- minimal, dependency-free (zlib only) gzip-aware iostreams + timer.
//
// Replaces the pieces of Eagle (FileUtils/Timer) and Boost.Iostreams that the GRiD
// C++ tools used to need. The only external requirement is zlib (-lz), which is
// available on virtually every system, so the tools build from this repo alone and
// the resulting binary has no Boost/Eagle runtime dependency.
//
//   GzIfstream  : reads gzip *or plain* files transparently (zlib's gzread does this)
//   GzOfstream  : writes gzip if the filename ends in ".gz", otherwise plain text
//   Timer       : update_time() returns seconds elapsed since the previous call

#ifndef GRID_GZSTREAM_H
#define GRID_GZSTREAM_H

#include <zlib.h>

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <string>
#include <vector>

namespace gridgz {

class GzInBuf : public std::streambuf {
 public:
  GzInBuf() : file_(nullptr), buf_(1 << 16) {}
  ~GzInBuf() { close(); }

  bool open(const char *path) {
    close();
    file_ = gzopen(path, "rb");
    if (!file_) return false;
#if ZLIB_VERNUM >= 0x1240
    gzbuffer(file_, 1 << 18);
#endif
    setg(buf_.data(), buf_.data(), buf_.data());
    return true;
  }

  void close() {
    if (file_) {
      gzclose(file_);
      file_ = nullptr;
    }
    setg(buf_.data(), buf_.data(), buf_.data());
  }

  bool is_open() const { return file_ != nullptr; }

 protected:
  int_type underflow() override {
    if (!file_) return traits_type::eof();
    if (gptr() < egptr()) return traits_type::to_int_type(*gptr());
    int n = gzread(file_, buf_.data(), (unsigned)buf_.size());
    if (n <= 0) return traits_type::eof();
    setg(buf_.data(), buf_.data(), buf_.data() + n);
    return traits_type::to_int_type(*gptr());
  }

 private:
  gzFile file_;
  std::vector<char> buf_;
};

class GzOutBuf : public std::streambuf {
 public:
  GzOutBuf() : file_(nullptr), buf_(1 << 16) { reset(); }
  ~GzOutBuf() { close(); }

  bool open(const char *path) {
    close();
    std::string p(path);
    bool gz = p.size() >= 3 && p.compare(p.size() - 3, 3, ".gz") == 0;
    // "wT" = write without compression (zlib "direct" mode) for non-.gz names
    file_ = gzopen(path, gz ? "wb" : "wT");
    if (!file_) return false;
#if ZLIB_VERNUM >= 0x1240
    gzbuffer(file_, 1 << 18);
#endif
    reset();
    return true;
  }

  void close() {
    if (file_) {
      flush_buf();
      gzclose(file_);
      file_ = nullptr;
    }
    reset();
  }

  bool is_open() const { return file_ != nullptr; }

 protected:
  int_type overflow(int_type c) override {
    if (!file_) return traits_type::eof();
    if (flush_buf() < 0) return traits_type::eof();
    if (!traits_type::eq_int_type(c, traits_type::eof())) {
      *pptr() = traits_type::to_char_type(c);
      pbump(1);
    }
    return traits_type::not_eof(c);
  }

  int sync() override { return flush_buf() < 0 ? -1 : 0; }

 private:
  void reset() { setp(buf_.data(), buf_.data() + buf_.size()); }

  int flush_buf() {
    int n = (int)(pptr() - pbase());
    if (n > 0 && file_) {
      if (gzwrite(file_, pbase(), (unsigned)n) != n) return -1;
    }
    reset();
    return n;
  }

  gzFile file_;
  std::vector<char> buf_;
};

}  // namespace gridgz

class GzIfstream : public std::istream {
 public:
  GzIfstream() : std::istream(&buf_) {}

  void openOrExit(const char *path) {
    clear();
    if (!buf_.open(path)) {
      std::cerr << "ERROR: Unable to open file for reading: " << path << std::endl;
      std::exit(1);
    }
  }
  void close() { buf_.close(); }

 private:
  gridgz::GzInBuf buf_;
};

class GzOfstream : public std::ostream {
 public:
  GzOfstream() : std::ostream(&buf_) {}

  void openOrExit(const char *path) {
    clear();
    if (!buf_.open(path)) {
      std::cerr << "ERROR: Unable to open file for writing: " << path << std::endl;
      std::exit(1);
    }
  }
  void close() { buf_.close(); }

 private:
  gridgz::GzOutBuf buf_;
};

class Timer {
 public:
  Timer() : last_(std::chrono::steady_clock::now()) {}
  double update_time() {
    auto now = std::chrono::steady_clock::now();
    double s = std::chrono::duration<double>(now - last_).count();
    last_ = now;
    return s;
  }

 private:
  std::chrono::steady_clock::time_point last_;
};

#endif  // GRID_GZSTREAM_H
