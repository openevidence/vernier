#pragma once
#include <unistd.h>
#include <cerrno>
#include <cstdint>
namespace vernier {
// The same transfer size as the writer's integrity pass. All reads are from the
// open index, never from a pathname that could have been replaced since load.
inline constexpr size_t INDEX_BUFFER_BYTES = 1U << 22;
inline bool index_read(int fd, size_t at, void* dst, size_t n) noexcept {
    auto* p = static_cast<uint8_t*>(dst);
    while (n) {
        const ssize_t got = ::pread(fd, p, n, static_cast<off_t>(at));
        if (got < 0 && errno == EINTR) continue;
        if (got <= 0) return false;
        n -= size_t(got); at += size_t(got); p += got;
    }
    return true;
}

}
