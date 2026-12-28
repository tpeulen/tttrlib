// SPDX-License-Identifier: BSD-3-Clause
/*!
 * \file Threads.h
 * \brief Whether this process can start threads, and how many workers to use.
 *
 * A web page cannot (WebAssembly without threads), nor can a process that has reached the
 * limit of its account: `std::thread` throws there. Code that takes the number of its workers
 * from a caller, a setting or an environment variable passes it through usable_threads(); code
 * that always hands its work to a thread asks threads_available() and does the work itself.
 * The number of cores needs neither: a web page reports one.
 */
#ifndef TTTRLIB_THREADS_H
#define TTTRLIB_THREADS_H

#include <system_error>
#include <thread>

namespace tttrlib {

/// True if this process can start a thread. Found by starting one, once.
inline bool threads_available() {
    static const bool available = [] {
        try {
            std::thread([] {}).join();
            return true;
        } catch (const std::system_error&) {
            return false;
        }
    }();
    return available;
}

/// \a wanted workers, or one (the calling thread) where no thread can be started.
template <class T>
T usable_threads(T wanted) {
    return wanted > T(1) && !threads_available() ? T(1) : wanted;
}

}  // namespace tttrlib

#endif  // TTTRLIB_THREADS_H
