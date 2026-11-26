#ifndef TTTRLIB_RECORD_ENCODERS_H
#define TTTRLIB_RECORD_ENCODERS_H

#include <cstdint>
#include <cstdio>
#include <cstddef>

namespace tttrlib {

/*!
 * Encode events straight from four arrays into vendor records.
 *
 * The same encoders TTTR::write_*_events use (one encoder per record type, not
 * a second copy), read from the caller's arrays: RecordStreamWriter used to copy
 * every chunk into a TTTR first. Records go out in blocks of
 * TTTRLIB_WRITE_BLOCK_BYTES (default 64 KiB) and are all written when this
 * returns, so an ftell afterwards sees them.
 *
 * \param state the record type's carried counter (macro-time overflows, or the
 *        previous macro time for Confocor3) -- resumable across chunks.
 * \return false if the record type has no encoder (nothing written).
 *
 * Internal: not part of the Python API.
 */
bool encode_records(FILE* fp, int record_type,
                    const unsigned long long* macro_times, const unsigned short* micro_times,
                    const signed char* routing_channels, const signed char* event_types,
                    std::size_t n, std::uint64_t* state);

} // namespace tttrlib

#endif
