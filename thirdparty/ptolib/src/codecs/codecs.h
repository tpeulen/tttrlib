// SPDX-License-Identifier: MIT
#ifndef PTOLIB_DETAIL_CODECS_H
#define PTOLIB_DETAIL_CODECS_H
#include <ptolib/ptolib.h>
// Internal to one ptolib build: never exported, so a library that carries
// ptolib cannot lend another one its (maybe older) codec table.
#if defined(__GNUC__) && !defined(_WIN32)
#define PTOLIB_INTERNAL __attribute__((visibility("hidden")))
#else
#define PTOLIB_INTERNAL
#endif
namespace pto { namespace detail {
PTOLIB_INTERNAL std::vector<Codec> builtin_codecs();
/// The most bytes one coded byte decodes to. Zstandard: a block of 128 KiB takes 3 bytes.
const std::uint64_t kZstdMaxRatio = 43691;
const std::uint64_t kLz4MaxRatio = 255;
const std::uint64_t kDeflateMaxRatio = 1032;
/// Whether `n` coded bytes can hold `raw_size` decoded ones; a ratio of 0 sets no limit.
inline bool within_ratio(std::uint64_t ratio, std::uint64_t n, std::uint64_t raw_size) {
    return ratio == 0 || raw_size / ratio <= n;
}
/// The same for the codec registered under a name.
PTOLIB_INTERNAL bool can_expand_to(const std::string& codec, std::uint64_t n, std::uint64_t raw_size);
PTOLIB_INTERNAL Codec zstd_codec();
PTOLIB_INTERNAL Codec brotli_codec();
PTOLIB_INTERNAL Codec lz4_codec();
PTOLIB_INTERNAL Codec deflate_codec();
}}  // namespace pto::detail
#endif
