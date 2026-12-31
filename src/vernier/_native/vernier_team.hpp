#pragma once
#include <algorithm>
#include <condition_variable>
#include <exception>
#include <functional>
#include <mutex>
#include <thread>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace vernier {

// Worker pool that can either reuse the process OpenMP team (use_omp=true, zero
// duplicate thread pool beside libgomp) or run on dedicated std::threads
// (use_omp=false, for the 2-thread reader/mapper pipeline without nesting).
class PacketTeam {
public:
    explicit PacketTeam(int n, bool use_omp = false)
        : n_(std::max(1, n)), use_omp_(use_omp) {
#ifndef _OPENMP
        use_omp_ = false;
#endif
        if (!use_omp_) {
            threads_.reserve(size_t(n_ - 1));
            try {
                for (int i = 1; i < n_; ++i) threads_.emplace_back([this, i] { loop(i); });
            } catch (...) {
                close();
                throw;
            }
        }
    }
    PacketTeam(const PacketTeam&) = delete;
    PacketTeam& operator=(const PacketTeam&) = delete;
    ~PacketTeam() { close(); }

    size_t size() const { return size_t(n_); }

    template <class Fn>
    void run(Fn&& fn) {
        if (n_ == 1) { fn(0); return; }
#ifdef _OPENMP
        if (use_omp_) {
            std::exception_ptr err;
            std::mutex err_mu;
            #pragma omp parallel num_threads(n_)
            {
                const int actual = std::max(1, omp_get_num_threads());
                const int tid = omp_get_thread_num();
                try {
                    for (int slot = tid; slot < n_; slot += actual) fn(slot);
                } catch (...) {
                    std::lock_guard<std::mutex> g(err_mu);
                    if (!err) err = std::current_exception();
                }
            }
            if (err) std::rethrow_exception(err);
            return;
        }
#endif
        std::function<void(int)> task(std::forward<Fn>(fn));
        std::exception_ptr err;
        {
            std::lock_guard<std::mutex> lk(mu_);
            task_ = &task; err_ = nullptr; active_ = n_ - 1; ++epoch_;
        }
        cv_.notify_all();
        try { task(0); } catch (...) { err = std::current_exception(); }
        std::unique_lock<std::mutex> lk(mu_);
        done_.wait(lk, [this] { return active_ == 0; });
        task_ = nullptr;
        if (!err) err = err_;
        if (err) std::rethrow_exception(err);
    }

    template <class Fn>
    void ranges(size_t count, Fn&& fn) {
        run([&](int tid) {
            const size_t first = (count * size_t(tid)) / size_t(n_);
            const size_t last = (count * size_t(tid + 1)) / size_t(n_);
            if (first < last) fn(size_t(tid), first, last);
        });
    }

    void close() {
        if (!threads_.empty()) {
            {
                std::lock_guard<std::mutex> lk(mu_);
                stop_ = true; ++epoch_;
            }
            cv_.notify_all();
            for (auto& t : threads_) if (t.joinable()) t.join();
            threads_.clear();
        }
        n_ = 1;
    }

private:
    void loop(int tid) {
        uint64_t seen = 0;
        for (;;) {
            std::function<void(int)>* task = nullptr;
            {
                std::unique_lock<std::mutex> lk(mu_);
                cv_.wait(lk, [&] { return epoch_ != seen; });
                seen = epoch_;
                if (stop_) return;
                task = task_;
            }
            std::exception_ptr err;
            try { (*task)(tid); } catch (...) { err = std::current_exception(); }
            std::lock_guard<std::mutex> lk(mu_);
            if (err && !err_) err_ = err;
            if (--active_ == 0) done_.notify_one();
        }
    }

    int n_ = 1;
    bool use_omp_ = false;
    std::vector<std::thread> threads_;
    std::mutex mu_;
    std::condition_variable cv_, done_;
    std::function<void(int)>* task_ = nullptr;
    std::exception_ptr err_;
    uint64_t epoch_ = 0;
    int active_ = 0;
    bool stop_ = false;
};

} // namespace vernier
