// SPDX-License-Identifier: BSD-3-Clause
#ifndef TTTRLIB_INFO_H
#define TTTRLIB_INFO_H

#include <cstdlib>
#include <cstring>
#include <iostream>

#ifdef _OPENMP
#include <omp.h>
#endif

#define RECORD_PHOTON               0
#define RECORD_MARKER               1

// Routing-channel identifiers for position markers. Position-sensitive photon
// streams (e.g. Photonscore LINCam) store each photon's (x, y) location as two
// marker events (event_type == RECORD_MARKER) that precede the photon; the
// coordinate value is carried in the marker's micro time. These constants tag
// which coordinate a marker carries. They are only meaningful on marker events,
// so they do not collide with photon routing channels.
#define MARKER_POSITION_X           0
#define MARKER_POSITION_Y           1

// Maximum number of routing channels (can be overridden via CMake)
#ifndef TTTRLIB_MAX_ROUTING_CHANNELS
#define TTTRLIB_MAX_ROUTING_CHANNELS 256
#endif

// The TTTRLIB_X86_FEATURES / TTTRLIB_COMPILE_AVX / TTTRLIB_COMPILE_NEON macros
// below are answers from the compiler that builds the library. A wrapper
// generator (SWIG) runs its OWN preprocessor over this header and defines none
// of the architecture macros, so any of these it exported as a bindings
// constant would read 0 on every platform — observed as
// tttrlib.TTTRLIB_COMPILE_NEON == 0 on an arm64 build whose NEON kernels were
// compiled in and running (BUGS 2026-08-11). Hidden from SWIG entirely; a
// binding asks get_avx_compiled() / get_neon_compiled() below, which the
// library's compiler evaluated.
#ifndef SWIG

// CPUID for runtime CPU feature detection (x86/x64 only)
#if (defined(__x86_64__) || defined(_M_X64) || defined(__i386__) || defined(_M_IX86))
    #if defined(__GNUC__) || defined(__clang__)
        #include <cpuid.h>
    #elif defined(_MSC_VER)
        #include <intrin.h>
    #endif
    #define TTTRLIB_X86_FEATURES 1
#else
    #define TTTRLIB_X86_FEATURES 0
#endif

// -----------------------------------------------------------------------------
// SIMD (AVX/FMA) compile-in and runtime-dispatch control
// -----------------------------------------------------------------------------
// The library ships a single portable binary that contains BOTH scalar and AVX
// code paths and selects between them at runtime (see cpu_features below).
//
// TTTRLIB_COMPILE_AVX == 1 means the AVX intrinsic kernels are compiled into the
// binary. We do this on any x86 target regardless of the baseline ISA the rest
// of the translation unit is built with: the per-function target attributes
// below make the intrinsics valid inside individual kernels even when the TU is
// compiled without -mavx, so scalar code stays portable to non-AVX CPUs while
// the AVX kernels are only *entered* after a runtime CPU-feature check.
#if TTTRLIB_X86_FEATURES
    #define TTTRLIB_COMPILE_AVX 1
    #include <immintrin.h>
#else
    #define TTTRLIB_COMPILE_AVX 0
#endif

// Per-function code-generation attributes. On GCC/Clang these enable AVX/FMA
// instruction selection for a single function without applying -mavx globally
// (which would let the compiler emit AVX in scalar code and crash on old CPUs).
// A function tagged TTTRLIB_TARGET_AVX_FMA must only be *called* when the CPU
// actually supports FMA (guard with cpu_features::get_fma_enabled()); likewise
// TTTRLIB_TARGET_AVX with get_avx_enabled(). MSVC accepts AVX/FMA intrinsics
// unconditionally and needs no such attribute.
#if TTTRLIB_COMPILE_AVX && (defined(__GNUC__) || defined(__clang__))
    #define TTTRLIB_TARGET_AVX      __attribute__((target("avx")))
    #define TTTRLIB_TARGET_AVX_FMA  __attribute__((target("avx,fma")))
#else
    #define TTTRLIB_TARGET_AVX
    #define TTTRLIB_TARGET_AVX_FMA
#endif

// ARM NEON (AArch64). Unlike AVX, NEON is a MANDATORY part of the AArch64
// baseline ISA: it is always present, needs no CPUID check and no per-function
// target attribute. We only wire NEON kernels for the few hot loops where they
// measurably beat the autovectorized scalar code (double-precision NEON is only
// 2-wide, so memory-bound ops are better left to the autovectorizer). Runtime
// opt-out via TTTRLIB_USE_NEON=0.
#if (defined(__aarch64__) || defined(_M_ARM64))
    #define TTTRLIB_COMPILE_NEON 1
    #include <arm_neon.h>
#else
    #define TTTRLIB_COMPILE_NEON 0
#endif

#endif // ifndef SWIG

// Runtime CPU feature detection
namespace tttrlib {
namespace cpu_features {
    
    // Detect CPU features at runtime using CPUID
    /// @brief Ask the processor whether it has the AVX and the FMA instructions.
    ///
    /// On a processor that is not x86 both answers are false. Environment variables are not
    /// read here; get_avx_enabled() and get_fma_enabled() add them. In Python the two
    /// arguments are C++ references that a Python bool cannot stand for, so the call raises a
    /// TypeError there: use get_avx_enabled() and get_fma_enabled().
    /// @param has_avx receives true if the processor has AVX
    /// @param has_fma receives true if the processor has FMA
    inline void detect_features(bool& has_avx, bool& has_fma) {
        has_avx = false;
        has_fma = false;
        
#if TTTRLIB_X86_FEATURES
    #if defined(_MSC_VER)
        // MSVC
        int cpu_info[4];
        __cpuid(cpu_info, 0);
        int n_ids = cpu_info[0];
        
        if (n_ids >= 1) {
            __cpuidex(cpu_info, 1, 0);
            has_avx = (cpu_info[2] & (1 << 28)) != 0;  // ECX bit 28
            has_fma = (cpu_info[2] & (1 << 12)) != 0;  // ECX bit 12
        }
    #elif defined(__GNUC__) || defined(__clang__)
        // GCC/Clang
        unsigned int eax, ebx, ecx, edx;
        if (__get_cpuid(1, &eax, &ebx, &ecx, &edx)) {
            has_avx = (ecx & bit_AVX) != 0;
            has_fma = (ecx & bit_FMA) != 0;
        }
    #endif
#endif
        // On non-x86 architectures (e.g., ARM), AVX/FMA are not available
    }
    
    // Cross-platform helper to safely get environment variable
    /// @brief Read an environment variable. A helper of the functions of this file.
    ///
    /// On Windows the value is copied into `buffer`. On other systems the buffer is not used
    /// and the text of the system is returned.
    /// @param env_var_name name of the environment variable
    /// @param buffer memory for the value (used on Windows only)
    /// @param buffer_size size of buffer (bytes)
    /// @return the value, or a null pointer (None in Python) when the variable is not set; on
    ///         Windows also when the value does not fit into the buffer
    inline const char* safe_getenv(const char* env_var_name, char* buffer, size_t buffer_size) {
#ifdef _WIN32
        size_t required_size = 0;
        errno_t err = getenv_s(&required_size, buffer, buffer_size, env_var_name);
        return (err == 0 && required_size > 0) ? buffer : nullptr;
#else
        (void)buffer;       // Unused on non-Windows
        (void)buffer_size;  // Unused on non-Windows
        return std::getenv(env_var_name);
#endif
    }
    
    // Helper to check if string represents a false value
    /// @brief Tell whether a text means "switched off". A helper of the functions of this file.
    /// @param value the text; it must not be a null pointer (None in Python)
    /// @return true for "0", "false", "FALSE", "off" and "OFF"; false for every other text
    inline bool is_false_value(const char* value) {
        return std::strcmp(value, "0") == 0 || 
               std::strcmp(value, "false") == 0 || 
               std::strcmp(value, "FALSE") == 0 ||
               std::strcmp(value, "off") == 0 ||
               std::strcmp(value, "OFF") == 0;
    }
    
    // Helper to check environment variable for feature override
    /// @brief Read an on/off switch from an environment variable. A helper of the functions of
    /// this file.
    /// @param env_var_name name of the environment variable
    /// @param default_value the answer when the variable is not set
    /// @return default_value when the variable is not set; false when its value is "0",
    ///         "false", "FALSE", "off" or "OFF"; true for every other value
    inline bool is_feature_enabled_by_env(const char* env_var_name, bool default_value) {
        char env_buffer[256];
        const char* env_val = safe_getenv(env_var_name, env_buffer, sizeof(env_buffer));
        
        if (env_val != nullptr) {
            return !is_false_value(env_val);
        }
        return default_value;
    }
    
    // Whether the AVX kernels were compiled into this binary (and not
    // force-disabled by a TTTRLIB_WITH_AVX=0 scalar-only build). Whether they
    // RUN on this CPU is get_avx_enabled(). A function, never an exported
    // macro: the answer must come from the compiler that built the library,
    // not from a wrapper generator's preprocessor (see the SWIG note above).
    /// @brief Whether the AVX code of the library is in this build.
    ///
    /// True on x86 processors, unless the library was built with TTTRLIB_WITH_AVX=0. It does
    /// not say whether the code runs on this computer: get_avx_enabled() does.
    /// @return true if the AVX code was compiled in
    inline bool get_avx_compiled() {
#if defined(TTTRLIB_WITH_AVX) && (TTTRLIB_WITH_AVX == 0)
        return false;
#else
        return TTTRLIB_COMPILE_AVX != 0;
#endif
    }

    // Whether the NEON kernels were compiled into this binary. On AArch64 they
    // always are (NEON is baseline ISA); the runtime opt-out is
    // get_neon_enabled().
    /// @brief Whether the NEON code of the library is in this build.
    ///
    /// True on 64-bit ARM processors, false on all others. get_neon_enabled() says whether the
    /// code is used.
    /// @return true if the NEON code was compiled in
    inline bool get_neon_compiled() {
        return TTTRLIB_COMPILE_NEON != 0;
    }

    // Get AVX status (CPU detection + environment override)
    /// @brief Whether the library uses its AVX code on this computer.
    ///
    /// False when the AVX code is not in the build. Otherwise the processor decides, unless the
    /// environment variable TTTRLIB_USE_AVX is set: "0", "false", "FALSE", "off" or "OFF"
    /// switch AVX off, every other value switches it on, also on a processor without AVX. The
    /// variable is read at every call.
    /// @return true if AVX code is used
    inline bool get_avx_enabled() {
        if (!get_avx_compiled()) {
            return false;
        }

        bool has_avx = false;
        bool has_fma = false;
        detect_features(has_avx, has_fma);
        return is_feature_enabled_by_env("TTTRLIB_USE_AVX", has_avx);
    }
    
    // Get FMA status (CPU detection + environment override)
    /// @brief Whether the library uses its FMA code (fused multiply-add) on this computer.
    ///
    /// False when get_avx_enabled() is false. Otherwise the processor decides, unless the
    /// environment variable TTTRLIB_USE_FMA is set: "0", "false", "FALSE", "off" or "OFF"
    /// switch FMA off, every other value switches it on, also on a processor without FMA.
    /// @return true if FMA code is used
    inline bool get_fma_enabled() {
        bool has_avx = false;
        bool has_fma = false;
        detect_features(has_avx, has_fma);
        
        // FMA requires AVX
        if (!get_avx_enabled()) return false;
        
        return is_feature_enabled_by_env("TTTRLIB_USE_FMA", has_fma);
    }
    
    // Get NEON status. NEON is guaranteed present on AArch64, so this is a
    // compile-time capability with an environment opt-out (TTTRLIB_USE_NEON=0).
    /// @brief Whether the library uses its NEON code on this computer.
    ///
    /// False when the NEON code is not in the build (every processor that is not 64-bit ARM).
    /// Otherwise true, unless the environment variable TTTRLIB_USE_NEON is "0", "false",
    /// "FALSE", "off" or "OFF". The variable is read at every call.
    /// @return true if NEON code is used
    inline bool get_neon_enabled() {
        if (!get_neon_compiled()) {
            return false;
        }
        return is_feature_enabled_by_env("TTTRLIB_USE_NEON", true);
    }

    // Get OpenMP status (compile-time + environment override)
    /// @brief Whether the library may run loops on several threads with OpenMP.
    ///
    /// Without the environment variable TTTRLIB_USE_OPENMP the answer is true for a build with
    /// OpenMP and false for a build without. With the variable set, "0", "false", "FALSE",
    /// "off" or "OFF" give false and every other value gives true, also for a build without
    /// OpenMP. The variable is read at every call.
    /// @return true if OpenMP is switched on
    inline bool get_openmp_enabled() {
#ifdef _OPENMP
        // OpenMP available at compile time
        bool default_enabled = true;
#else
        // OpenMP not available at compile time
        bool default_enabled = false;
#endif
        return is_feature_enabled_by_env("TTTRLIB_USE_OPENMP", default_enabled);
    }
    
    // Get number of OpenMP threads (respects OMP_NUM_THREADS and TTTRLIB_NUM_THREADS)
    /// @brief The number of OpenMP threads that the environment variables ask for.
    ///
    /// TTTRLIB_NUM_THREADS is read first, then OMP_NUM_THREADS; a value that is not a whole
    /// number above 0 is skipped.
    /// @return the number of threads; 0 when no variable gives one (OpenMP then takes its own
    ///         default); always 1 for a build without OpenMP
    inline int get_openmp_num_threads() {
#ifdef _OPENMP
        char env_buffer[32];
        
        // Check TTTRLIB-specific override first
        const char* tttr_threads = safe_getenv("TTTRLIB_NUM_THREADS", env_buffer, sizeof(env_buffer));
        if (tttr_threads != nullptr) {
            int n = std::atoi(tttr_threads);
            if (n > 0) return n;
        }
        
        // Fall back to OMP_NUM_THREADS or default
        const char* omp_threads = safe_getenv("OMP_NUM_THREADS", env_buffer, sizeof(env_buffer));
        if (omp_threads != nullptr) {
            int n = std::atoi(omp_threads);
            if (n > 0) return n;
        }
        
        // Default: use all available threads
        return 0; // 0 means use OpenMP default
#else
        return 1; // Single-threaded if OpenMP not available
#endif
    }
    
    // Configure OpenMP threads and optionally log settings
    // Returns: actual number of threads that will be used
    /// @brief Set the number of OpenMP threads from the environment variables and tell how many
    /// threads are used.
    ///
    /// If get_openmp_enabled() is true and get_openmp_num_threads() gives a number above 0,
    /// OpenMP is told to use that many threads. Otherwise nothing is changed.
    /// @param verbose if true, the setting is written to the log (standard error). Default:
    ///        false
    /// @return the number of threads: the number from the environment variables, else the
    ///         largest number OpenMP would use; 1 when OpenMP is switched off or not in the
    ///         build
    inline int configure_openmp(bool verbose = false) {
#ifdef _OPENMP
        bool use_openmp = get_openmp_enabled();
        int num_threads = get_openmp_num_threads();
        
        if (use_openmp && num_threads > 0) {
            omp_set_num_threads(num_threads);
        }
        
        if (verbose) {
            std::clog << "-- Parallel processing enabled: " << (use_openmp ? "yes" : "no") << std::endl;
            if (use_openmp) {
                int actual_threads = (num_threads > 0) ? num_threads : omp_get_max_threads();
                std::clog << "-- OpenMP threads: " << actual_threads << std::endl;
            }
        }
        
        return use_openmp ? ((num_threads > 0) ? num_threads : omp_get_max_threads()) : 1;
#else
        if (verbose) {
            std::clog << "-- Parallel processing enabled: no (OpenMP not available)" << std::endl;
        }
        return 1;
#endif
    }
    
} // namespace cpu_features

namespace env {

    // Returns whether macro-time compression should be enabled when reading
    /// @brief Whether the environment asks to compress the macro times of a file when it is
    /// read.
    ///
    /// The answer comes from the environment variable TTTR_COMPRESS_ON_READ: "0", "false",
    /// "FALSE", "off" or "OFF" give false; every other value, and no variable, give true. The
    /// library reads it once, when it is loaded, as the start value of the setting that
    /// TTTR.get_auto_compress_on_read() tells and TTTR.set_auto_compress_on_read() changes.
    /// This function reads the variable again at every call and does not see that setting.
    /// @return true if compression on reading is asked for
    inline bool compress_on_read_enabled() {
        char env_buffer[256];
        const char* env_val = cpu_features::safe_getenv("TTTR_COMPRESS_ON_READ", env_buffer, sizeof(env_buffer));
        if (env_val != nullptr) {
            return !cpu_features::is_false_value(env_val);
        }
        return true;  // ENABLED BY DEFAULT - compression bugs fixed, safe to use
    }

    // Initialize auto_compress_on_read with logging
    // This is used as a static initializer in TTTR class
    /// @brief The same answer as compress_on_read_enabled(). The library calls it once, when it
    /// is loaded, for the start value of TTTR.get_auto_compress_on_read().
    /// @return true if compression on reading is asked for by the environment
    inline bool init_auto_compress_on_read() {
        bool enabled = compress_on_read_enabled();
        // Note: Logging would require including Verbose.h, which creates circular dependency
        // So logging is handled in TTTR.cpp instead
        return enabled;
    }

} // namespace env

} // namespace tttrlib

#endif //TTTRLIB_INFO_H
