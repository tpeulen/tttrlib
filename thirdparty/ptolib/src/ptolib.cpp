// SPDX-License-Identifier: MIT
#include <ptolib/ptolib.h>
#include "codecs/codecs.h"

// The JSON header is only needed here, so its default is only set here: a
// translation unit that includes the declarations first and defines its own
// PTOLIB_JSON_INCLUDE before the implementation include is not second-guessed.
#ifndef PTOLIB_JSON_INCLUDE
#define PTOLIB_JSON_INCLUDE <nlohmann/json.hpp>
#endif

#include PTOLIB_JSON_INCLUDE

#include <cerrno>
#include <cctype>
#include <chrono>
#include <iostream>
#include <limits>
#include <random>
#include <set>
#include <sstream>
#include <thread>
#include <utility>

#include <system_error>
#include <sys/stat.h>
#include <sys/types.h>
#ifdef _WIN32
#  ifndef WIN32_LEAN_AND_MEAN
#    define WIN32_LEAN_AND_MEAN
#  endif
#  ifndef NOMINMAX
#    define NOMINMAX
#  endif
#  include <windows.h>
#  include <io.h>
#  include <fcntl.h>
#  include <share.h>
#  include <sys/stat.h>
#else
#  include <dirent.h>
#  include <fcntl.h>
#  include <sys/file.h>
#  include <unistd.h>
#endif

namespace pto {
namespace detail {

#ifdef _WIN32
#define PTOLIB_FSEEK64(fp, off, whence) _fseeki64((fp), static_cast<__int64>(off), (whence))
#define PTOLIB_FTELL64(fp) _ftelli64(fp)
inline std::wstring utf8_to_wide(const std::string& s) {
    if (s.empty()) return std::wstring();
    int len = MultiByteToWideChar(CP_UTF8, MB_ERR_INVALID_CHARS, s.c_str(), (int)s.size(), nullptr, 0);
    if (len <= 0) return std::wstring();
    std::wstring w(len, L'\0');
    MultiByteToWideChar(CP_UTF8, MB_ERR_INVALID_CHARS, s.c_str(), (int)s.size(), &w[0], len);
    return w;
}
/// fopen taking a UTF-8 path. _SH_DENYNO because a container is legitimately
/// read through a second handle while another handle holds it.
inline std::FILE* fopen_utf8(const std::string& path, const char* mode, bool report = true) {
    std::wstring wpath = utf8_to_wide(path);
    std::wstring wmode = utf8_to_wide(std::string(mode ? mode : "rb"));
    std::FILE* f = nullptr;
#if defined(_MSC_VER)
    f = _wfsopen(wpath.c_str(), wmode.c_str(), _SH_DENYNO);
#else
    f = _wfopen(wpath.c_str(), wmode.c_str());
#endif
    if (!f && report) std::cerr << "Error opening file: " << path << std::endl;
    return f;
}
#else
#define PTOLIB_FSEEK64(fp, off, whence) fseeko((fp), static_cast<off_t>(off), (whence))
#define PTOLIB_FTELL64(fp) ftello(fp)
inline std::FILE* fopen_utf8(const std::string& path, const char* mode, bool report = true) {
    std::FILE* f = std::fopen(path.c_str(), mode);
    if (!f && report) std::cerr << "Error opening file: " << path << std::endl;
    return f;
}
#endif

/// Atomic rename-over: what makes "write to a temporary, then rename" safe.
inline bool replace_file(const std::string& from, const std::string& to) {
#ifdef _WIN32
    return MoveFileExW(utf8_to_wide(from).c_str(), utf8_to_wide(to).c_str(),
                       MOVEFILE_REPLACE_EXISTING | MOVEFILE_COPY_ALLOWED) != 0;
#else
    return std::rename(from.c_str(), to.c_str()) == 0;
#endif
}

inline std::string lowered(std::string t) {
    for (char& c : t) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return t;
}


// ---------------------------------------------------------------------------
// A small filesystem, so the header compiles as C++14 and on a
// macOS floor below 10.15, where std::filesystem is not available. Only the
// operations the container needs, with std::filesystem's names and shapes so
// the call sites read the same.
// ---------------------------------------------------------------------------
namespace fs {

#ifdef _WIN32
inline bool is_sep(char c) { return c == '/' || c == '\\'; }
#else
inline bool is_sep(char c) { return c == '/'; }
#endif

class path {
public:
    path() {}
    path(const std::string& s) : s_(s) {}       // NOLINT: implicit, like std's
    path(const char* s) : s_(s ? s : "") {}
    const std::string& string() const { return s_; }
    std::string generic_string() const {
        std::string g = s_;
        for (char& c : g) if (c == '\\') c = '/';
        return g;
    }
    bool empty() const { return s_.empty(); }
    /// Everything after the last separator.
    path filename() const {
        std::size_t i = s_.size();
        while (i > 0 && !is_sep(s_[i - 1])) i--;
        return path(s_.substr(i));
    }
    /// Everything before the last separator, without it; "/" stays "/".
    path parent_path() const {
        std::size_t i = s_.size();
        while (i > 0 && !is_sep(s_[i - 1])) i--;
        if (i == 0) return path();
        std::size_t j = i;
        while (j > 1 && is_sep(s_[j - 1])) j--;   // collapse trailing separators, keep a root
        return path(s_.substr(0, j));
    }
    /// The last dot of the filename onwards; none for ".", ".." and dot-files.
    path extension() const {
        const std::string f = filename().string();
        if (f == "." || f == "..") return path();
        const std::size_t d = f.rfind('.');
        if (d == std::string::npos || d == 0) return path();
        return path(f.substr(d));
    }
    path stem() const {
        const std::string f = filename().string();
        const std::string e = extension().string();
        return path(f.substr(0, f.size() - e.size()));
    }
    bool is_absolute() const {
        if (s_.empty()) return false;
        if (is_sep(s_[0])) return true;
#ifdef _WIN32
        if (s_.size() >= 3 && std::isalpha(static_cast<unsigned char>(s_[0])) && s_[1] == ':' && is_sep(s_[2]))
            return true;
#endif
        return false;
    }
    path operator/(const path& rhs) const {
        if (rhs.is_absolute() || s_.empty()) return rhs;
        if (rhs.empty()) return *this;
        if (is_sep(s_[s_.size() - 1])) return path(s_ + rhs.s_);
        return path(s_ + "/" + rhs.s_);
    }
    bool operator<(const path& o) const { return s_ < o.s_; }
    bool operator==(const path& o) const { return s_ == o.s_; }
    bool operator!=(const path& o) const { return s_ != o.s_; }

private:
    std::string s_;
};

inline path u8path(const std::string& s) { return path(s); }

enum copy_options { none = 0, overwrite_existing = 1 };

#ifdef _WIN32
inline bool stat_of(const path& p, struct _stat64* st) {
    return _wstat64(utf8_to_wide(p.string()).c_str(), st) == 0;
}
typedef struct _stat64 stat_t;
#else
inline bool stat_of(const path& p, struct stat* st) { return ::stat(p.string().c_str(), st) == 0; }
typedef struct stat stat_t;
#endif

inline bool exists(const path& p) { stat_t st; return stat_of(p, &st); }

inline bool is_directory(const path& p, std::error_code& ec) {
    stat_t st;
    ec.clear();
    if (!stat_of(p, &st)) { ec = std::error_code(errno, std::generic_category()); return false; }
    return (st.st_mode & S_IFMT) == S_IFDIR;
}

inline bool is_regular_file(const path& p, std::error_code& ec) {
    stat_t st;
    ec.clear();
    if (!stat_of(p, &st)) { ec = std::error_code(errno, std::generic_category()); return false; }
    return (st.st_mode & S_IFMT) == S_IFREG;
}

inline std::uintmax_t file_size(const path& p, std::error_code& ec) {
    stat_t st;
    ec.clear();
    if (!stat_of(p, &st)) {
        ec = std::error_code(errno, std::generic_category());
        return static_cast<std::uintmax_t>(-1);
    }
    return static_cast<std::uintmax_t>(st.st_size);
}

inline std::uintmax_t file_size(const path& p) {
    std::error_code ec;
    const std::uintmax_t n = file_size(p, ec);
    if (ec) throw std::runtime_error("cannot size " + p.string() + ": " + ec.message());
    return n;
}

inline bool make_one_directory(const path& p) {
#ifdef _WIN32
    return _wmkdir(utf8_to_wide(p.string()).c_str()) == 0 || errno == EEXIST;
#else
    return ::mkdir(p.string().c_str(), 0777) == 0 || errno == EEXIST;
#endif
}

/// Every missing directory on the way to `p`. True if it exists afterwards.
inline bool create_directories(const path& p, std::error_code& ec) {
    ec.clear();
    if (p.empty()) return false;
    std::error_code probe;
    if (is_directory(p, probe)) return true;
    const path parent = p.parent_path();
    if (!parent.empty() && parent != p && !create_directories(parent, ec)) return false;
    if (!make_one_directory(p)) { ec = std::error_code(errno, std::generic_category()); return false; }
    return true;
}

/// Do the two names reach the same file? By identity, not by spelling.
inline bool equivalent(const path& a, const path& b, std::error_code& ec) {
    ec.clear();
    stat_t sa, sb;
    if (!stat_of(a, &sa) || !stat_of(b, &sb)) {
        ec = std::error_code(errno, std::generic_category());
        return false;
    }
#ifdef _WIN32
    // st_ino is 0 on Windows; compare the resolved full paths instead.
    wchar_t fa[4096], fb[4096];
    const DWORD na = GetFullPathNameW(utf8_to_wide(a.string()).c_str(), 4096, fa, nullptr);
    const DWORD nb = GetFullPathNameW(utf8_to_wide(b.string()).c_str(), 4096, fb, nullptr);
    if (na == 0 || nb == 0 || na >= 4096 || nb >= 4096) return false;
    return _wcsicmp(fa, fb) == 0;
#else
    return sa.st_dev == sb.st_dev && sa.st_ino == sb.st_ino;
#endif
}

inline bool copy_file(const path& from, const path& to, copy_options opts, std::error_code& ec) {
    ec.clear();
    if (opts != overwrite_existing && exists(to)) {
        ec = std::make_error_code(std::errc::file_exists);
        return false;
    }
    std::FILE* in = fopen_utf8(from.string(), "rb", false);
    if (in == nullptr) { ec = std::error_code(errno, std::generic_category()); return false; }
    std::FILE* out = fopen_utf8(to.string(), "wb", false);
    if (out == nullptr) { ec = std::error_code(errno, std::generic_category()); std::fclose(in); return false; }
    std::vector<unsigned char> buf(1u << 20);
    bool ok = true;
    for (;;) {
        const std::size_t n = std::fread(buf.data(), 1, buf.size(), in);
        if (n == 0) break;
        if (std::fwrite(buf.data(), 1, n, out) != n) { ok = false; break; }
    }
    if (std::ferror(in)) ok = false;
    std::fclose(in);
    if (std::fclose(out) != 0) ok = false;
    if (!ok) ec = std::make_error_code(std::errc::io_error);
    return ok;
}

inline std::vector<std::string> split_path(const std::string& s) {
    std::vector<std::string> parts;
    std::string cur;
    for (char c : s) {
        if (is_sep(c)) { if (!cur.empty()) parts.push_back(cur); cur.clear(); }
        else cur += c;
    }
    if (!cur.empty()) parts.push_back(cur);
    return parts;
}

/// `p` spelled from `base`, lexically: the common prefix dropped and a ".."
/// per remaining component of `base`. Both are taken as given, without
/// resolving symlinks -- what a directory walk needs, where `p` lies under
/// `base` by construction.
inline path relative(const path& p, const path& base, std::error_code& ec) {
    ec.clear();
    std::vector<std::string> a = split_path(p.string()), b = split_path(base.string());
    std::size_t i = 0;
    while (i < a.size() && i < b.size() && a[i] == b[i]) i++;
    std::string out;
    for (std::size_t k = i; k < b.size(); k++) { if (b[k] == ".") continue; out += out.empty() ? ".." : "/.."; }
    for (std::size_t k = i; k < a.size(); k++) { if (a[k] == ".") continue; out += out.empty() ? a[k] : "/" + a[k]; }
    if (out.empty()) out = ".";
    return path(out);
}

/// Every regular file under `dir`, recursively. Sets `ec` and returns false
/// if a directory on the way could not be read, so a caller can refuse a
/// partial listing.
inline bool list_regular_files(const path& dir, std::vector<path>& out, std::error_code& ec) {
    ec.clear();
#ifdef _WIN32
    WIN32_FIND_DATAW fd;
    const std::wstring pattern = utf8_to_wide((dir / path("*")).string());
    HANDLE h = FindFirstFileW(pattern.c_str(), &fd);
    if (h == INVALID_HANDLE_VALUE) { ec = std::error_code(static_cast<int>(GetLastError()), std::system_category()); return false; }
    do {
        int n = WideCharToMultiByte(CP_UTF8, 0, fd.cFileName, -1, nullptr, 0, nullptr, nullptr);
        std::string name(n > 0 ? n - 1 : 0, '\0');
        if (n > 1) WideCharToMultiByte(CP_UTF8, 0, fd.cFileName, -1, &name[0], n, nullptr, nullptr);
        if (name == "." || name == "..") continue;
        const path child = dir / path(name);
        if (fd.dwFileAttributes & FILE_ATTRIBUTE_DIRECTORY) {
            if (!list_regular_files(child, out, ec)) { FindClose(h); return false; }
        } else {
            out.push_back(child);
        }
    } while (FindNextFileW(h, &fd));
    FindClose(h);
#else
    DIR* d = ::opendir(dir.string().c_str());
    if (d == nullptr) { ec = std::error_code(errno, std::generic_category()); return false; }
    while (struct dirent* e = ::readdir(d)) {
        const std::string name = e->d_name;
        if (name == "." || name == "..") continue;
        const path child = dir / path(name);
        std::error_code kind_ec;
        if (is_directory(child, kind_ec)) {
            if (!list_regular_files(child, out, ec)) { ::closedir(d); return false; }
        } else if (is_regular_file(child, kind_ec)) {
            out.push_back(child);
        }
    }
    ::closedir(d);
#endif
    return true;
}

/// Every regular file under `dir`, recursively, skipping what cannot be read
/// -- a search for a moved file, where one locked folder must not end it.
inline void list_regular_files_tolerant(const path& dir, std::vector<path>& out) {
    std::error_code ec;
    std::vector<path> here;
#ifdef _WIN32
    WIN32_FIND_DATAW fd;
    const std::wstring pattern = utf8_to_wide((dir / path("*")).string());
    HANDLE h = FindFirstFileW(pattern.c_str(), &fd);
    if (h == INVALID_HANDLE_VALUE) return;
    do {
        int n = WideCharToMultiByte(CP_UTF8, 0, fd.cFileName, -1, nullptr, 0, nullptr, nullptr);
        std::string name(n > 0 ? n - 1 : 0, '\0');
        if (n > 1) WideCharToMultiByte(CP_UTF8, 0, fd.cFileName, -1, &name[0], n, nullptr, nullptr);
        if (name == "." || name == "..") continue;
        const path child = dir / path(name);
        if (fd.dwFileAttributes & FILE_ATTRIBUTE_DIRECTORY) list_regular_files_tolerant(child, out);
        else out.push_back(child);
    } while (FindNextFileW(h, &fd));
    FindClose(h);
#else
    DIR* d = ::opendir(dir.string().c_str());
    if (d == nullptr) return;
    while (struct dirent* e = ::readdir(d)) {
        const std::string name = e->d_name;
        if (name == "." || name == "..") continue;
        const path child = dir / path(name);
        if (is_directory(child, ec)) list_regular_files_tolerant(child, out);
        else if (is_regular_file(child, ec)) out.push_back(child);
    }
    ::closedir(d);
#endif
}

/// `p` with "." and ".." resolved lexically and separators made `/`; a root stays.
inline std::string lexically_normal(const std::string& p) {
    std::string g = path(p).generic_string();
    std::string root;
    if (!g.empty() && g[0] == '/') root = "/";
#ifdef _WIN32
    if (g.size() >= 2 && std::isalpha(static_cast<unsigned char>(g[0])) && g[1] == ':') {
        root = g.substr(0, 2) + "/";
        g = g.substr(2);
    }
#endif
    std::vector<std::string> out;
    for (const std::string& part : split_path(g)) {
        if (part == ".") continue;
        if (part == "..") {
            if (!out.empty() && out.back() != "..") out.pop_back();
            else if (root.empty()) out.push_back(part);
            continue;
        }
        out.push_back(part);
    }
    std::string s = root;
    for (std::size_t i = 0; i < out.size(); i++) s += (i ? "/" : "") + out[i];
    return s.empty() ? std::string(".") : s;
}

/// `p` made absolute against the working directory, normalised.
inline std::string absolute(const std::string& p) {
    if (path(p).is_absolute()) return lexically_normal(p);
#ifdef _WIN32
    wchar_t full[4096];
    const DWORD n = GetFullPathNameW(utf8_to_wide(p).c_str(), 4096, full, nullptr);
    if (n == 0 || n >= 4096) return lexically_normal(p);
    int m = WideCharToMultiByte(CP_UTF8, 0, full, -1, nullptr, 0, nullptr, nullptr);
    std::string s(m > 0 ? m - 1 : 0, '\0');
    if (m > 1) WideCharToMultiByte(CP_UTF8, 0, full, -1, &s[0], m, nullptr, nullptr);
    return lexically_normal(s);
#else
    char buf[4096];
    if (::getcwd(buf, sizeof buf) == nullptr) return lexically_normal(p);
    return lexically_normal(std::string(buf) + "/" + p);
#endif
}

/// Modification time, seconds since 1970; 0 when it cannot be read.
inline long long mtime_of(const path& p) {
    stat_t st;
    return stat_of(p, &st) ? static_cast<long long>(st.st_mtime) : 0;
}

/// Whether a file at `a` and the directory `b` (both existing, absolute) are on
/// one volume -- whether a relative path between them can be written at all.
inline bool same_volume(const std::string& a, const std::string& b) {
#ifdef _WIN32
    auto prefix = [](const std::string& s) {
        std::string g = path(s).generic_string();
        if (g.size() >= 2 && g[1] == ':') return std::string(1, static_cast<char>(std::tolower(static_cast<unsigned char>(g[0])))) + ":";
        if (g.rfind("//", 0) == 0) {   // \\server\share
            const std::size_t s1 = g.find('/', 2), s2 = s1 == std::string::npos ? s1 : g.find('/', s1 + 1);
            std::string unc = g.substr(0, s2);
            for (char& c : unc) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
            return unc;
        }
        return std::string();
    };
    return prefix(a) == prefix(b);
#else
    stat_t sa, sb;
    if (!stat_of(path(a), &sa) || !stat_of(path(b), &sb)) return true;
    return sa.st_dev == sb.st_dev;
#endif
}

}  // namespace fs

}  // namespace detail
}  // namespace pto

#define fseek64 PTOLIB_FSEEK64
#define ftell64 PTOLIB_FTELL64
#define open_file ::pto::detail::fopen_utf8
#define utf8_to_wide_path ::pto::detail::utf8_to_wide


// ===========================================================================
// DataStore implementation
// ===========================================================================
namespace pto {

[[noreturn]] void datastore_index_out_of_range(std::size_t index, std::size_t size) {
    throw std::out_of_range(
            "DataStore: row index " + std::to_string(index) +
            " is out of range for a column with " + std::to_string(size) +
            " rows.");
}


// --- column description ---------------------------------------------------------
//
// A column carries one extensible description rather than a growing list of
// members, and `name` is an attribute of it. Parsing happens here, on the way
// in, so that `name()` and `units()` stay references to stored strings: lookup
// is the hot path, and a store is asked for a column far more often than it is
// told about one.

namespace {

/// Descriptions nest a few levels. The JSON library works recursively, so one that nests
/// deeper than any description does would use up the stack.
const int kMaxJsonDepth = 128;

bool json_nests_too_deep(const std::string& text) {
    int depth = 0;
    bool in_string = false;
    for (std::size_t i = 0; i < text.size(); ++i) {
        const char c = text[i];
        if (in_string) {
            if (c == '\\') ++i;
            else if (c == '"') in_string = false;
        } else if (c == '"') {
            in_string = true;
        } else if (c == '[' || c == '{') {
            if (++depth > kMaxJsonDepth) return true;
        } else if (c == ']' || c == '}') {
            --depth;
        }
    }
    return false;
}

/// Discarded when the text is not JSON.
nlohmann::json parse_json(const std::string& text) {
    if (json_nests_too_deep(text)) return nlohmann::json(nlohmann::json::value_t::discarded);
    return nlohmann::json::parse(text, nullptr, false);
}

/// Reads msgpack for its nesting alone, and stops where it is too deep.
struct NestingCheck : nlohmann::json_sax<nlohmann::json> {
    int depth = 0;
    bool deeper() { return ++depth <= kMaxJsonDepth; }
    bool null() override { return true; }
    bool boolean(bool) override { return true; }
    bool number_integer(number_integer_t) override { return true; }
    bool number_unsigned(number_unsigned_t) override { return true; }
    bool number_float(number_float_t, const string_t&) override { return true; }
    bool string(string_t&) override { return true; }
    bool binary(binary_t&) override { return true; }
    bool start_object(std::size_t) override { return deeper(); }
    bool key(string_t&) override { return true; }
    bool end_object() override { --depth; return true; }
    bool start_array(std::size_t) override { return deeper(); }
    bool end_array() override { --depth; return true; }
    bool parse_error(std::size_t, const std::string&, const nlohmann::detail::exception&) override {
        return false;
    }
};

/// Read one string attribute out of a JSON object, or "" if it is not there.
std::string attribute_of(const std::string& blob, const std::string& key) {
    if (blob.empty()) return std::string();
    const nlohmann::json j = parse_json(blob);
    if (j.is_discarded() || !j.is_object()) return std::string();
    const auto it = j.find(key);
    if (it == j.end() || it->is_null()) return std::string();
    return it->is_string() ? it->get<std::string>() : it->dump();
}

/// Set one attribute of a JSON object held as text, creating it if need be.
std::string with_attribute(const std::string& blob, const std::string& key,
                           const nlohmann::json& value) {
    nlohmann::json j = nlohmann::json::object();
    if (!blob.empty()) {
        nlohmann::json parsed = parse_json(blob);
        if (!parsed.is_discarded() && parsed.is_object()) j = std::move(parsed);
    }
    if (value.is_null()) j.erase(key);
    else j[key] = value;
    return j.empty() ? std::string() : j.dump();
}

/// The string overload, where "" erases rather than storing an empty string.
std::string with_attribute(const std::string& blob, const std::string& key,
                           const std::string& value) {
    return with_attribute(blob, key,
                          value.empty() ? nlohmann::json() : nlohmann::json(value));
}

/*!
 * \brief The `na` attribute as ranges, or empty when there is none.
 *
 * Two spellings are read and one is written. `{"rows":[a,b],"why":"..."}` is
 * what this library writes, because the reason is the point. `[a,b]` is
 * accepted because it is what a person types by hand, and refusing it would
 * make the shorter form a silent no-op rather than an error.
 *
 * Anything else is ignored rather than rejected: `na` is one key of a free-form
 * description, and a caller who put something else under that name should not
 * find their column unreadable.
 */
std::vector<NaRange> na_ranges_of(const std::string& blob) {
    std::vector<NaRange> out;
    if (blob.empty()) return out;
    const nlohmann::json j = parse_json(blob);
    if (j.is_discarded() || !j.is_object()) return out;
    const auto it = j.find("na");
    if (it == j.end() || !it->is_array()) return out;

    for (const nlohmann::json& e : *it) {
        NaRange r;
        const nlohmann::json* rows = nullptr;
        if (e.is_array()) {
            rows = &e;
        } else if (e.is_object()) {
            const auto f = e.find("rows");
            if (f != e.end()) rows = &(*f);
            const auto w = e.find("why");
            if (w != e.end() && w->is_string()) r.why = w->get<std::string>();
        }
        if (rows == nullptr || !rows->is_array() || rows->size() != 2) continue;
        if (!(*rows)[0].is_number_unsigned() || !(*rows)[1].is_number_unsigned()) continue;
        r.first = (*rows)[0].get<std::size_t>();
        r.last = (*rows)[1].get<std::size_t>();
        if (r.last > r.first) out.push_back(r);
    }
    return out;
}

}  // namespace

std::vector<unsigned char> metadata_to_msgpack(const std::string& json_text) {
    if (json_text.empty()) return std::vector<unsigned char>();
    const nlohmann::json parsed = parse_json(json_text);
    if (parsed.is_discarded())
        throw std::invalid_argument("column metadata is not JSON: " + json_text);
    return nlohmann::json::to_msgpack(parsed);
}

std::string metadata_from_msgpack(const unsigned char* bytes, std::size_t n) {
    if (bytes == nullptr || n == 0) return std::string();
    NestingCheck nesting;
    if (!nlohmann::json::sax_parse(bytes, bytes + n, &nesting, nlohmann::json::input_format_t::msgpack))
        return std::string();
    const nlohmann::json parsed =
        nlohmann::json::from_msgpack(bytes, bytes + n, true, false);
    if (parsed.is_discarded() || !parsed.is_object()) return std::string();
    return parsed.dump();
}

void Column::set_metadata(const std::string& json) {
    if (json.empty()) {
        metadata_.clear();
        units_.clear();
        na_.clear();
        return;
    }
    const nlohmann::json parsed = parse_json(json);
    if (parsed.is_discarded())
        throw std::invalid_argument("column metadata is not JSON: " + json);
    if (!parsed.is_object())
        throw std::invalid_argument("column metadata must be a JSON object, got " +
                                    std::string(parsed.type_name()));
    metadata_ = parsed.dump();
    units_ = attribute_of(metadata_, "units");
    na_ = na_ranges_of(metadata_);
    const std::string named = attribute_of(metadata_, "name");
    if (!named.empty()) name_ = named;
}

void Column::set_name(std::string s) {
    name_ = std::move(s);
    // Only recorded in the description when there is one to record it in: a
    // column that was never described should not acquire a description merely
    // by being named, or every column in every file grows a JSON object.
    if (!metadata_.empty()) metadata_ = with_attribute(metadata_, "name", name_);
}

void Column::set_units(std::string s) {
    units_ = std::move(s);
    metadata_ = with_attribute(metadata_, "units", units_);
    if (!metadata_.empty() && !name_.empty())
        metadata_ = with_attribute(metadata_, "name", name_);
}

std::string Column::attribute(const std::string& key) const {
    return attribute_of(metadata_, key);
}

void Column::set_attribute(const std::string& key, const std::string& value) {
    metadata_ = with_attribute(metadata_, key, value);
    if (key == "units") units_ = value;
    if (key == "name" && !value.empty()) name_ = value;
    // A string value is never a range list, so this clears rather than parses --
    // set_attribute("na", "[[2,4]]") stores the characters, and the column has
    // no missing rows as a result of it.
    if (key == "na") na_ = na_ranges_of(metadata_);
}

std::string Column::attribute_json(const std::string& key) const {
    if (metadata_.empty()) return std::string();
    const nlohmann::json j = parse_json(metadata_);
    if (j.is_discarded() || !j.is_object()) return std::string();
    const auto it = j.find(key);
    if (it == j.end()) return std::string();
    return it->dump();
}

void Column::set_attribute_json(const std::string& key,
                                const std::string& json_value) {
    nlohmann::json value;                       // null, which erases
    if (!json_value.empty()) {
        value = parse_json(json_value);
        if (value.is_discarded())
            throw std::invalid_argument("attribute '" + key +
                                        "' is not JSON: " + json_value);
    }
    metadata_ = with_attribute(metadata_, key, value);
    // The cached attributes stay in step however they were set. A non-string
    // value for either name is not what they mean, so it caches as empty rather
    // than as the text of a number.
    if (key == "units") units_ = value.is_string() ? value.get<std::string>() : std::string();
    if (key == "name" && value.is_string()) name_ = value.get<std::string>();
    if (key == "na") na_ = na_ranges_of(metadata_);
}

void Column::add_na_range(std::size_t first, std::size_t last,
                          const std::string& why) {
    if (last <= first) return;
    // A column that already carries bits gets bits. Two representations in one
    // column would put both paths in every reader for no gain -- and the bits
    // are already allocated, so the range would save nothing anyway.
    if (!mask_.empty()) {
        materialise_mask(n_);
        const std::size_t end = last < n_ ? last : n_;
        for (std::size_t i = first; i < end; i++) mask_.set(i, false);
        return;
    }

    nlohmann::json entry = nlohmann::json::object();
    entry["rows"] = nlohmann::json::array({first, last});
    if (!why.empty()) entry["why"] = why;

    nlohmann::json list = nlohmann::json::array();
    const std::string existing = attribute_json("na");
    if (!existing.empty()) {
        nlohmann::json parsed = parse_json(existing);
        if (!parsed.is_discarded() && parsed.is_array()) list = std::move(parsed);
    }
    list.push_back(entry);
    metadata_ = with_attribute(metadata_, "na", list);
    na_ = na_ranges_of(metadata_);
}

// --- combining and subsetting ---------------------------------------------

void DataStore::append_rows(const DataStore& other, Join join) {
    if (&other == this)
        throw std::invalid_argument("append_rows: a store cannot be appended to itself");

    const std::size_t before = n_rows_, added = other.n_rows_;

    // Types first, over every column both sides have, so a conflict is found
    // BEFORE anything has been appended. Half-appending and then throwing would
    // leave a store no caller could put back.
    for (const Column& c : other.columns_) {
        const int i = find(c.name());
        if (i >= 0 && columns_[i].type() != c.type())
            throw std::invalid_argument(
                    "append_rows: column '" + c.name() + "' is " +
                    column_type_name(columns_[i].type()) + " here and " +
                    column_type_name(c.type()) + " there");
    }

    if (join == Join::Inner) {
        // Drop what the other side does not have, before appending, so the
        // result is the intersection rather than the union with holes in it.
        for (int i = n_columns() - 1; i >= 0; i--)
            if (other.find(columns_[i].name()) < 0) remove_column(i);
    }

    // The label is what a range can say and a zero bit cannot: which table did
    // not have this column. A store with no label falls back to saying that
    // much, since "absent in <nothing>" would read as a bug.
    const std::string source = other.label().empty()
            ? std::string("a store with no label")
            : ("'" + other.label() + "'");

    for (Column& mine : columns_) {
        const int j = other.find(mine.name());
        if (j >= 0) mine.append_from(other.column(j));
        // Outer; Inner dropped it above
        else mine.append_missing(added, "absent in " + source);
    }

    if (join == Join::Outer) {
        for (const Column& c : other.columns_) {
            if (find(c.name()) >= 0) continue;
            // New to us: the rows we already had were never measured for it.
            const int k = add_column(c.name(), c.type());
            columns_[k].set_metadata(c.metadata());
            columns_[k].append_missing(
                    before, "absent in " + (label_.empty()
                            ? std::string("a store with no label") : "'" + label_ + "'"));
            columns_[k].append_from(c);
        }
    }

    n_rows_ = before + added;
    // A gate over the old rows says nothing about the new ones, and silently
    // extending it either way would be a guess. Clearing is the honest move and
    // it is what select_all() means.
    row_mask_.clear();
}

void DataStore::append_columns(const DataStore& other, OnDuplicate on_duplicate) {
    if (&other == this)
        throw std::invalid_argument("append_columns: a store cannot be appended to itself");
    if (other.n_rows_ != n_rows_)
        throw std::invalid_argument(
                "append_columns: " + std::to_string(n_rows_) + " rows here and " +
                std::to_string(other.n_rows_) + " there; these describe different rows");

    if (on_duplicate == OnDuplicate::Refuse) {
        for (const Column& c : other.columns_)
            if (find(c.name()) >= 0)
                throw std::invalid_argument(
                        "append_columns: both stores have a column '" + c.name() +
                        "'; pass keep-first to keep this one");
    }

    for (const Column& c : other.columns_) {
        if (find(c.name()) >= 0) continue;        // KeepFirst
        const int k = add_column(c.name(), c.type());
        columns_[k].set_metadata(c.metadata());
        columns_[k].append_from(c);
    }
}

void DataStore::take_into(DataStore& out, const int* take_rows, int n_take_rows) const {
    const std::size_t n = n_take_rows < 0 ? 0 : static_cast<std::size_t>(n_take_rows);
    for (std::size_t k = 0; k < n; k++)
        if (take_rows[k] < 0 || static_cast<std::size_t>(take_rows[k]) >= n_rows_)
            throw std::invalid_argument(
                    "take: row " + std::to_string(take_rows[k]) + " is outside a store of " +
                    std::to_string(n_rows_) + " rows");

    out.release();
    out.set_label(label_);
    for (const Column& c : columns_) {
        const int k = out.add_column(c.name(), c.type());
        out.columns_[k].take_from(c, take_rows, n);
    }
    out.n_rows_ = n;
    // No row mask: the result IS the selection. Copying the old one across
    // would gate the gate.
}

void DataStore::compact_into(DataStore& out) const {
    std::vector<int> rows;
    rows.reserve(n_selected());
    for (std::size_t i = 0; i < n_rows_; i++)
        if (row_selected(i)) rows.push_back(static_cast<int>(i));
    take_into(out, rows.empty() ? nullptr : rows.data(), static_cast<int>(rows.size()));
}

void DataStore::copy_into(DataStore& out) const {
    // The copy constructor is the whole implementation; assigning through it
    // keeps one definition of what "a copy of a store" means rather than a
    // second walk of the tree that has to be kept in step with it.
    out = *this;
}

/*!
 * The single registry instance.
 *
 * Out of line on purpose: as an inline function-local static it was duplicated
 * between the core library and the Python extension, because the extension is
 * built with hidden visibility and the symbol could not be merged. Stores
 * created on one side were then invisible to a listing taken from the other.
 */
DataStoreRegistry& DataStoreRegistry::instance() {
    static DataStoreRegistry r;
    return r;
}

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <vector>

namespace {

//! Widening an Int64/UInt64 column to double is exact only to 2^53. Beyond
//! that an `==` would match the wrong rows, so refuse rather than answer
//! wrongly.
void check_exactly_representable(const pto::Column& c,
                                 const std::string& name, std::size_t n) {
    const double limit = 9007199254740992.0;  // 2^53
    if (c.type() == pto::ColumnType::Int64) {
        const std::int64_t* v = c.i64_ptr();
        for (std::size_t i = 0; i < n; ++i) {
            if (std::fabs(static_cast<double>(v[i])) > limit) {
                throw std::invalid_argument(
                    "select_expression: column '" + name +
                    "' holds Int64 values beyond 2^53, which double-precision "
                    "evaluation cannot represent exactly");
            }
        }
    } else if (c.type() == pto::ColumnType::UInt64) {
        // The accessor's own type: `std::uint64_t` is `unsigned long` on Linux
        // and `unsigned long long` on macOS, so naming it here would compile on
        // one and not the other.
        const unsigned long long* v = c.u64_ptr();
        for (std::size_t i = 0; i < n; ++i) {
            if (static_cast<double>(v[i]) > limit) {
                throw std::invalid_argument(
                    "select_expression: column '" + name +
                    "' holds UInt64 values beyond 2^53, which double-precision "
                    "evaluation cannot represent exactly");
            }
        }
    }
}

//! Whether the engine can read this column's memory directly.
/*! Bool is bit-packed and String is dictionary codes; neither is a numeric
    buffer the block loader can walk. Such a column is widened into the
    program's own double buffer instead -- correct, one copy slower, and both
    are rare in a gate. */
bool engine_readable(pto::ColumnType t) {
    return t != pto::ColumnType::Bool &&
           t != pto::ColumnType::String;
}

pto::ExprScalarType expr_type_of(pto::ColumnType t) {
    using pto::ColumnType;
    using pto::ExprScalarType;
    switch (t) {
        case ColumnType::Float64: return ExprScalarType::Float64;
        case ColumnType::Float32: return ExprScalarType::Float32;
        case ColumnType::Int64: return ExprScalarType::Int64;
        case ColumnType::Int32: return ExprScalarType::Int32;
        case ColumnType::Int16: return ExprScalarType::Int16;
        case ColumnType::Int8: return ExprScalarType::Int8;
        case ColumnType::UInt64: return ExprScalarType::UInt64;
        case ColumnType::UInt32: return ExprScalarType::UInt32;
        case ColumnType::UInt16: return ExprScalarType::UInt16;
        default: return ExprScalarType::UInt8;
    }
}

//! Widen one column into a double buffer through its own typed pointer.
/*! Used for the columns the engine cannot read in place (Bool, String); the
    engine-readable types convert a block at a time as the block loader walks
    them and never come here. The obvious loop, `value_at(i)` per row,
    dispatches on the column's type once per element, which for a few hundred
    thousand rows costs far more than the arithmetic it feeds. */
template<typename T>
inline void widen_typed(const T* v, std::size_t n, double* dst) {
    for (std::size_t i = 0; i < n; ++i) dst[i] = static_cast<double>(v[i]);
}

void widen_column(const pto::Column& c, std::size_t n, double* dst) {
    using pto::ColumnType;
    switch (c.type()) {
        case ColumnType::Float64: widen_typed(c.f64_ptr(), n, dst); break;
        case ColumnType::Float32: widen_typed(c.f32_ptr(), n, dst); break;
        case ColumnType::Int64:   widen_typed(c.i64_ptr(), n, dst); break;
        case ColumnType::Int32:   widen_typed(c.i32_ptr(), n, dst); break;
        case ColumnType::Int16:   widen_typed(c.i16_ptr(), n, dst); break;
        case ColumnType::Int8:    widen_typed(c.i8_ptr(),  n, dst); break;
        case ColumnType::UInt64:  widen_typed(c.u64_ptr(), n, dst); break;
        case ColumnType::UInt32:  widen_typed(c.u32_ptr(), n, dst); break;
        case ColumnType::UInt16:  widen_typed(c.u16_ptr(), n, dst); break;
        case ColumnType::UInt8:   widen_typed(c.u8_ptr(),  n, dst); break;
        default:
            // Bool and String have no numeric buffer to walk; the generic
            // accessor is right for them and they are short cases anyway.
            for (std::size_t i = 0; i < n; ++i) dst[i] = c.value_at(i);
            break;
    }
}

}  // namespace

//! A compiled query, and whatever the evaluator that took it needs.
/*! Held so a repeated gate -- which is what an interactive selection is --
    costs only its evaluation. */
struct DataStore::ExpressionProgram {
    //! The block-vectorised program.
    ExpressionEngine engine;
    //! Column index per free name, in the order the engine lists them.
    std::vector<int> indices;
    //! Rebuilt per evaluation: a column's buffer moves when it is resized.
    std::vector<ExprColumn> columns;

    //! Per-name widening buffer, filled only for the columns the engine
    //! cannot read in place (Bool, String).
    std::vector<std::vector<double> > values;

    std::size_t n = 0;
    //! The types the plan was built for. A column replaced by one of another
    //! type changes which evaluator is right, so the plan is rebuilt rather
    //! than reused against memory it would now read wrongly.
    std::vector<ColumnType> types;
};

namespace {

bool same_types(const std::vector<ColumnType>& want,
                const std::vector<ColumnType>& got) {
    return want.size() == got.size() &&
           std::equal(want.begin(), want.end(), got.begin());
}

}  // namespace

void DataStore::clear_expression_cache() const { expression_cache_.clear(); }

BitMask DataStore::expression_mask(const std::string& expr) const {
    BitMask m(n_rows_, false);
    if (n_rows_ == 0) return m;

    // The types of the columns this query would read now, so a plan built
    // against a column that has since been replaced by one of another type is
    // rebuilt rather than reused.
    std::vector<ColumnType> types_now;
    if (expression_cache_.count(expr)) {
        const std::shared_ptr<ExpressionProgram>& cached = expression_cache_[expr];
        if (cached) {
            types_now.reserve(cached->indices.size());
            for (int index : cached->indices) types_now.push_back(column(index).type());
        }
    }

    std::shared_ptr<ExpressionProgram>& slot = expression_cache_[expr];
    if (!slot || slot->n != n_rows_ || !same_types(slot->types, types_now)) {
        const std::string translated = ExpressionEngine::normalise(expr);
        const std::vector<std::string> names =
            ExpressionEngine::free_variables(translated);

        std::shared_ptr<ExpressionProgram> program =
            std::make_shared<ExpressionProgram>();
        program->n = n_rows_;
        program->indices.reserve(names.size());
        for (const std::string& name : names) {
            const int i = find(name);
            if (i < 0) {
                throw std::invalid_argument("select_expression: unknown column '" +
                                        name + "'");
            }
            program->indices.push_back(i);
            program->types.push_back(column(i).type());
        }
        // compile() reports rather than throws; a query the engine will not
        // take is refused here, loudly. There is no second evaluator to fall
        // through to -- the ExprTk fallback silently answered multi-argument
        // functions from element 0, and a gate that keeps the wrong rows is
        // worse than one that refuses (T-20260831-13).
        if (!program->engine.compile(expr) ||
            program->engine.variables().size() != names.size()) {
            throw std::invalid_argument(
                "select_expression: cannot compile '" + expr +
                "': the expression uses syntax or a function the evaluator "
                "does not implement");
        }
        program->values.resize(names.size());
        slot = program;
    }

    ExpressionProgram& program = *slot;
    // A column shorter than the store is read only as far as it goes; the rows
    // past its end have no value and so cannot satisfy a condition. Their bits
    // stay clear, which is what the mask was built with.
    std::size_t rows = n_rows_;
    for (int index : program.indices) {
        rows = std::min(rows, column(index).size());
    }
    if (rows == 0) return m;

    program.columns.clear();
    program.columns.reserve(program.indices.size());
    for (std::size_t k = 0; k < program.indices.size(); ++k) {
        const Column& c = column(program.indices[k]);
        check_exactly_representable(c, c.name(), rows);
        ExprColumn ec;
        if (engine_readable(c.type())) {
            ec.data = c.data_ptr();
            ec.type = expr_type_of(c.type());
        } else {
            // Bool and String have no numeric buffer the block loader can
            // walk; widen them into this program's own doubles. Correct, one
            // copy slower, and the whole query keeps the engine's semantics
            // rather than an interpreter's.
            program.values[k].resize(rows);
            widen_column(c, rows, program.values[k].data());
            ec.data = program.values[k].data();
            ec.type = ExprScalarType::Float64;
        }
        ec.is_vector = true;
        program.columns.push_back(ec);
    }
    // Straight into the mask's own words: no float per row, and no second
    // pass to pack what the block loop already carried as bytes.
    program.engine.compute_mask(program.columns, rows, m.words());

    apply_validity(program.indices, m);
    return m;
}

//! Clear the bit of every row a referenced column marks as not measured.
/*! The rule \ref select_range already follows: "not measured" cannot satisfy a
    condition. Where no referenced column has anything missing -- the common
    case -- nothing is read at all.
 *
 *  \ref Column::validity is asked rather than \ref Column::has_mask, so a
 *  column that records its gaps as ranges rather than bits is honoured too;
 *  asking has_mask() skipped those silently.
 */
void DataStore::apply_validity(const std::vector<int>& indices, BitMask& m) const {
    for (int index : indices) {
        const Column& c = column(index);
        if (!c.has_missing()) continue;
        // A validity mask shorter than the store leaves the tail clear, which
        // is the same answer as "that row has no value".
        m.and_with(c.validity());
    }
}

void DataStore::select_expression(const std::string& expr, Combine how) {
    BitMask m = expression_mask(expr);
    apply(m, how);
}

std::size_t DataStore::count_expression(const std::string& expr) const {
    return expression_mask(expr).count();
}

}  // namespace pto

// ===========================================================================
// ExpressionEngine implementation
// ===========================================================================
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <utility>

#include <atomic>
#ifndef _WIN32
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#endif

// Which SIMD tiers this build carries. On x86 they have numbers: 1 SSE2, 2 AVX,
// 3 AVX2, 4 AVX-512 (F, BW, DQ and VL).
//
// PTOLIB_SIMD_BASE is the tier the whole file is compiled for: SSE2, or what
// flags like `-march=native` and `/arch:AVX2` say, or 0 without any. GCC and
// Clang compile the kernels once more for each tier above it, up to
// PTOLIB_SIMD_TOP, with a target attribute on every function, and the CPU
// decides at run time. MSVC has no such attribute: there the base tier is all.
//
// macOS stops at AVX2. It reports the AVX-512 state of a thread as absent until
// the first such instruction, and up to 12.1 a signal destroyed the mask
// registers.
#if defined(__x86_64__) || defined(_M_X64) || defined(__i386__) || defined(_M_IX86)
#define PTOLIB_SIMD_X86 1
#else
#define PTOLIB_SIMD_X86 0
#endif
#if !PTOLIB_SIMD_X86
#define PTOLIB_SIMD_BASE 0
#elif defined(__AVX512F__) && defined(__AVX512BW__) && defined(__AVX512DQ__) && defined(__AVX512VL__)
#define PTOLIB_SIMD_BASE 4
#elif defined(__AVX2__)
#define PTOLIB_SIMD_BASE 3
#elif defined(__AVX__)
#define PTOLIB_SIMD_BASE 2
#elif defined(__SSE2__) || defined(_M_X64) || (defined(_M_IX86_FP) && _M_IX86_FP >= 2)
#define PTOLIB_SIMD_BASE 1
#else
#define PTOLIB_SIMD_BASE 0
#endif
#if PTOLIB_SIMD_BASE == 0 || PTOLIB_SIMD_BASE == 4 || !(defined(__GNUC__) || defined(__clang__))
#define PTOLIB_SIMD_TOP PTOLIB_SIMD_BASE
#elif defined(__APPLE__)
#define PTOLIB_SIMD_TOP 3
#else
#define PTOLIB_SIMD_TOP 4
#endif
#if PTOLIB_SIMD_BASE > 0
#include <immintrin.h>
#endif
// A compiler that does not know one of these strings may drop the whole
// attribute with no more than a warning. Each stands on a function with an
// intrinsic of its tier for that reason: without the attribute that is an error.
#if PTOLIB_SIMD_TOP > PTOLIB_SIMD_BASE
#include <cpuid.h>
#define PTOLIB_TARGET_AVX __attribute__((target("avx")))
#define PTOLIB_TARGET_AVX2 __attribute__((target("avx2")))
#define PTOLIB_TARGET_AVX512 __attribute__((target("avx512f,avx512bw,avx512dq,avx512vl")))
#else
#define PTOLIB_TARGET_AVX
#define PTOLIB_TARGET_AVX2
#define PTOLIB_TARGET_AVX512
#endif
#if (defined(__ARM_NEON) || defined(__ARM_NEON__)) && defined(__aarch64__)
#define PTOLIB_SIMD_NEON 1
#include <arm_neon.h>
#else
#define PTOLIB_SIMD_NEON 0
#endif

namespace pto {

namespace {

// ---------------------------------------------------------------------------
// The instruction set
// ---------------------------------------------------------------------------

// OP_SAVE and OP_LOADC are what common subexpression elimination emits: a
// repeated subtree is computed once, copied into a cache slot, and every later
// occurrence becomes a load of that slot rather than the whole subtree again.
enum OpKind { OP_CONST = 0, OP_VAR, OP_BIN, OP_FUN, OP_POWC, OP_SAVE, OP_LOADC };
enum BinOp {
    B_ADD = 0, B_SUB, B_MUL, B_DIV, B_POW,
    B_LT, B_LE, B_GT, B_GE, B_EQ, B_NE, B_AND, B_OR
};
enum FunOp {
    F_NEG = 0, F_ABS, F_EXP, F_SQRT, F_LOG, F_LOG10,
    F_SIN, F_COS, F_TAN, F_NOT, F_POW2, F_MIN2, F_MAX2,
    // Added 2026-08-31 so a consumer could delete its own evaluator and the
    // vendored ExprTk behind it. These are the functions
    // that were reachable *and correct* in that fallback; without them,
    // dropping it would have been a capability regression, and `floor(x/2)`
    // is the case that proved it. Spelled as numpy spells them, because
    // numpy is what callers compare against.
    F_FLOOR, F_CEIL, F_ROUND, F_TRUNC, F_SIGN,
    F_ASIN, F_ACOS, F_ATAN, F_SINH, F_COSH, F_TANH,
    F_LOG2, F_EXPM1, F_LOG1P, F_DEG2RAD, F_RAD2DEG, F_ERF, F_ERFC,
    F_ATAN2, F_HYPOT,
    // Added 2026-09-02 so the DataStore could drop its ExprTk fallback
    // entirely (T-20260831-13): these were the last reachable-and-correct
    // arity-1/2 names that still forced a query onto it. The names that
    // remain reserved but unimplemented (clamp, inrange, if, avg, ...) now
    // refuse at compile time instead of being answered wrongly.
    F_ROOT, F_LOGN, F_FRAC
};

//! 512 rows: eight 64-bit mask words, and a double stack slot of 4 kB.
const std::size_t kBlock = 512;
//! Deepest expression the block stack will carry: 64 x 4 kB of doubles.
const int kMaxDepth = 64;
//! How many repeated subtrees may be kept aside at once.
const int kMaxCache = 16;

bool binary_function(int f) {
    return f == F_POW2 || f == F_MIN2 || f == F_MAX2 ||
           f == F_ATAN2 || f == F_HYPOT || f == F_ROOT || f == F_LOGN;
}

int function_id(const std::string& n) {
    if (n == "abs" || n == "fabs") return F_ABS;
    if (n == "exp") return F_EXP;
    if (n == "sqrt") return F_SQRT;
    if (n == "log") return F_LOG;
    if (n == "log10") return F_LOG10;
    if (n == "sin") return F_SIN;
    if (n == "cos") return F_COS;
    if (n == "tan") return F_TAN;
    if (n == "pow") return F_POW2;
    if (n == "min" || n == "minimum") return F_MIN2;
    if (n == "max" || n == "maximum") return F_MAX2;
    if (n == "floor") return F_FLOOR;
    if (n == "ceil") return F_CEIL;
    if (n == "round") return F_ROUND;
    if (n == "trunc") return F_TRUNC;
    if (n == "sign" || n == "sgn") return F_SIGN;
    if (n == "asin" || n == "arcsin") return F_ASIN;
    if (n == "acos" || n == "arccos") return F_ACOS;
    if (n == "atan" || n == "arctan") return F_ATAN;
    if (n == "sinh") return F_SINH;
    if (n == "cosh") return F_COSH;
    if (n == "tanh") return F_TANH;
    if (n == "log2") return F_LOG2;
    if (n == "expm1") return F_EXPM1;
    if (n == "log1p") return F_LOG1P;
    if (n == "deg2rad" || n == "radians") return F_DEG2RAD;
    if (n == "rad2deg" || n == "degrees") return F_RAD2DEG;
    if (n == "erf") return F_ERF;
    if (n == "erfc") return F_ERFC;
    if (n == "atan2" || n == "arctan2") return F_ATAN2;
    if (n == "hypot") return F_HYPOT;
    if (n == "root") return F_ROOT;
    if (n == "logn") return F_LOGN;
    if (n == "frac") return F_FRAC;
    return -1;
}

//! Names the engine resolves itself, so they are not free variables.
/*! Longer than the set of functions the evaluator implements: a name in here
    that the evaluator does not know makes \ref compile fail rather than turn
    into a column nobody can supply. */
bool is_reserved(const std::string& name) {
    static const char* kNames[] = {
        "abs", "fabs", "exp", "sqrt", "log", "log10", "log2", "sin", "cos",
        "tan", "asin", "acos", "atan", "atan2", "sinh", "cosh", "tanh", "pow",
        "min", "max", "minimum", "maximum", "avg", "sum", "floor", "ceil",
        "round", "sgn", "erf", "erfc", "frac", "trunc", "clamp", "inrange",
        "root", "hypot", "logn", "expm1", "log1p", "deg2rad", "rad2deg",
        "not", "and", "or", "xor", "nand", "nor", "if", "else", "while",
        "for", "true", "false", "pi", "epsilon", "inf", "e"};
    for (const char* n : kNames) {
        if (name == n) return true;
    }
    return false;
}

//! Python's precedence: or < and < not < comparison < +- < */ < unary- < **.
/*! Spaced by two so the two prefix operators fit between the binary ones: `not`
    binds looser than a comparison and tighter than `and`, unary minus binds
    looser than `**` and tighter than `*`. \see unary_precedence */
int precedence(int op) {
    switch (op) {
        case B_OR: return -4;
        case B_AND: return -2;
        case B_LT: case B_LE: case B_GT:
        case B_GE: case B_EQ: case B_NE: return 0;
        case B_ADD: case B_SUB: return 2;
        case B_MUL: case B_DIV: return 4;
        case B_POW: return 8;
        default: return -6;
    }
}

//! Where a pending prefix operator sits in the same ladder.
/*! Load-bearing, and it was missing: a pending unary minus used to be flushed
    only once its operand was complete, and never when the operand ended in a
    `**`. So `-g**2 < 0` compiled as `-((g**2) < 0)` -- a negated *boolean* --
    where Python means `(-(g**2)) < 0`. Anything of the shape
    "unary minus, then `**`, then something that binds looser" was wrong. */
int unary_precedence(int f) { return (f == F_NOT) ? -1 : 6; }

struct Token {
    int kind = 0;  //!< 0 number, 1 name, 2 operator, 3 '(', 4 ')', 5 ','
    double number = 0.0;
    std::string name;
    int op = 0;
    bool unary = false;
};

//! Tokenise, marking a leading +/- as unary.
/*! False for any character this evaluator does not know, which is how an
    expression it cannot represent is refused rather than half-parsed. */
bool tokenize(const std::string& s, std::vector<Token>* out) {
    std::size_t i = 0;
    bool value_before = false;
    while (i < s.size()) {
        const char c = s[i];
        if (std::isspace(static_cast<unsigned char>(c))) { ++i; continue; }
        if (std::isdigit(static_cast<unsigned char>(c)) || c == '.') {
            char* end = nullptr;
            const double v = std::strtod(s.c_str() + i, &end);
            if (end == s.c_str() + i) return false;
            const std::size_t stop = static_cast<std::size_t>(end - s.c_str());
            // A number may not run straight into a name. Without this "1e+"
            // tokenises as 1, +, e and quietly evaluates to 3.718 -- the one
            // hole a separate validating parser used to cover.
            if (stop < s.size() &&
                (std::isalnum(static_cast<unsigned char>(s[stop])) ||
                 s[stop] == '_' || s[stop] == '.')) {
                return false;
            }
            Token t; t.kind = 0; t.number = v; out->push_back(t);
            i = stop;
            value_before = true;
            continue;
        }
        if (std::isalpha(static_cast<unsigned char>(c)) || c == '_') {
            std::size_t j = i;
            while (j < s.size() &&
                   (std::isalnum(static_cast<unsigned char>(s[j])) || s[j] == '_')) {
                ++j;
            }
            Token t; t.name = s.substr(i, j - i);
            if (t.name == "and" || t.name == "or") {
                t.kind = 2; t.op = (t.name == "and") ? B_AND : B_OR;
                value_before = false;
            } else if (t.name == "not") {
                // Unary; carried as a function so it binds looser than a
                // comparison, which is what makes "not x > 2" mean
                // "not (x > 2)" as it does in Python.
                t.kind = 2; t.op = B_AND; t.unary = true; t.name = "not";
                value_before = false;
            } else {
                t.kind = 1;
                value_before = true;
            }
            out->push_back(t);
            i = j;
            continue;
        }
        Token t;
        if (c == '(') { t.kind = 3; value_before = false; }
        else if (c == ')') { t.kind = 4; value_before = true; }
        else if (c == ',') { t.kind = 5; value_before = false; }
        else if (c == '+' || c == '-') {
            t.kind = 2; t.op = (c == '+') ? B_ADD : B_SUB;
            t.unary = !value_before; value_before = false;
        } else if (c == '^') { t.kind = 2; t.op = B_POW; value_before = false; }
        else if (c == '*') { t.kind = 2; t.op = B_MUL; value_before = false; }
        else if (c == '/') { t.kind = 2; t.op = B_DIV; value_before = false; }
        else if (c == '<') {
            t.kind = 2; t.op = B_LT;
            if (i + 1 < s.size() && s[i + 1] == '=') { t.op = B_LE; ++i; }
            value_before = false;
        } else if (c == '>') {
            t.kind = 2; t.op = B_GT;
            if (i + 1 < s.size() && s[i + 1] == '=') { t.op = B_GE; ++i; }
            value_before = false;
        } else if (c == '=' && i + 1 < s.size() && s[i + 1] == '=') {
            t.kind = 2; t.op = B_EQ; ++i; value_before = false;
        } else if (c == '!' && i + 1 < s.size() && s[i + 1] == '=') {
            t.kind = 2; t.op = B_NE; ++i; value_before = false;
        } else {
            return false;
        }
        out->push_back(t);
        ++i;
    }
    return true;
}

// ---------------------------------------------------------------------------
// Scalar arithmetic
//
// The constant folder calls exactly these, so a folded subtree is bit-identical
// to what the evaluator's own scalar path would have produced at run time --
// only *when* the arithmetic happens changes.
// ---------------------------------------------------------------------------

//! numpy's `minimum`: a NaN in either operand propagates.
/*! The ternary form this replaces -- `(a > b) ? b : a` -- is neither numpy's
    rule nor C's `fmin`, and made `min` non-commutative under NaN:
    `min(y, nan)` was `y` while `min(nan, y)` was `nan`. */
template <typename T>
inline T numpy_min(T a, T b) {
    if (a != a) return a;
    if (b != b) return b;
    return (b < a) ? b : a;
}

template <typename T>
inline T numpy_max(T a, T b) {
    if (a != a) return a;
    if (b != b) return b;
    return (b > a) ? b : a;
}

inline double apply_binary_scalar(int f, double a, double b) {
    switch (f) {
        case F_POW2: return std::pow(a, b);
        case F_MIN2: return numpy_min(a, b);
        case F_ATAN2: return std::atan2(a, b);
        case F_HYPOT: return std::hypot(a, b);
        // ExprTk's spellings, kept at ExprTk's semantics so a query that used
        // the fallback answers the same after its removal.
        case F_ROOT: return std::pow(a, 1.0 / b);
        case F_LOGN: return std::log(a) / std::log(b);
        default: return numpy_max(a, b);
    }
}

inline double apply_scalar_fun(int f, double a) {
    switch (f) {
        case F_NEG: return -a;
        case F_ABS: return std::fabs(a);
        case F_EXP: return std::exp(a);
        case F_SQRT: return std::sqrt(a);
        case F_LOG: return std::log(a);
        case F_LOG10: return std::log10(a);
        case F_SIN: return std::sin(a);
        case F_COS: return std::cos(a);
        case F_TAN: return std::tan(a);
        // numpy's truthiness, not ExprTk's `> 0.5`: anything not zero is true,
        // which keeps a negative value and a NaN true.
        case F_NOT: return (a != 0.0) ? 0.0 : 1.0;
        case F_FLOOR: return std::floor(a);
        case F_CEIL: return std::ceil(a);
        // std::round is half-away-from-zero; numpy's `round` is half-to-even,
        // and a gate on a .5 boundary would disagree. std::nearbyint follows
        // the current rounding mode, which is round-to-nearest-even.
        case F_ROUND: return std::nearbyint(a);
        case F_TRUNC: return std::trunc(a);
        // numpy's sign: -1, 0 or 1, and NaN for NaN -- not copysign, which
        // has no zero case and would turn 0 into 1.
        case F_SIGN: return (a > 0.0) ? 1.0 : ((a < 0.0) ? -1.0
                                                        : (a != a ? a : 0.0));
        case F_ASIN: return std::asin(a);
        case F_ACOS: return std::acos(a);
        case F_ATAN: return std::atan(a);
        case F_SINH: return std::sinh(a);
        case F_COSH: return std::cosh(a);
        case F_TANH: return std::tanh(a);
        case F_LOG2: return std::log2(a);
        case F_EXPM1: return std::expm1(a);
        case F_LOG1P: return std::log1p(a);
        case F_DEG2RAD: return a * (3.14159265358979323846 / 180.0);
        case F_RAD2DEG: return a * (180.0 / 3.14159265358979323846);
        case F_ERF: return std::erf(a);
        case F_ERFC: return std::erfc(a);
        // Fractional part with ExprTk's (and C's) toward-zero convention:
        // frac(-1.25) is -0.25, not 0.75.
        case F_FRAC: return a - std::trunc(a);
        default: return a;
    }
}

// ---------------------------------------------------------------------------
// Block kernels, per SIMD tier
//
// Templated on the working type, because the two callers differ in it: a gate
// over float32 columns runs in float32 (twice the lanes, and bit-for-bit what
// numpy gives over the same columns) while everything else runs in double.
//
// The kernels are plain loops -- one loop per operator, `__restrict` on every
// pointer, no branch inside -- because that is the shape every compiler
// vectorises to the full width of whatever it is targeting, and it was
// measured to beat hand-written lane-by-lane intrinsics by a factor of two on
// the comparisons. Intrinsics remain in exactly two places where the compiler
// will not do it: the square root, which libm's errno contract keeps scalar,
// and the bit packing at the end of a gate, which has no loop form a
// vectoriser recognises.
//
// One set of kernel bodies is stamped out once per tier by PTOLIB_SIMD_KERNELS.
// The base tier is whatever the whole file is compiled for: SSE2 on x86-64,
// NEON on aarch64, the plain scalar loops elsewhere. On x86 with GCC or Clang
// an AVX, an AVX2 and an AVX-512 tier are compiled beside it with a target
// attribute on every kernel, so the same loops come out 256 and 512 bits wide,
// and the widest one the CPU has is chosen at run time (see \ref simd_tier).
// The block loops reach the chosen tier through a table of function pointers:
// one indirect call per 512-row block operation, which does not register.
//
// The tiers agree bit for bit. Every operation is one IEEE operation per lane
// (add, sub, mul, div, sqrt, compare, sign bit), no kernel contains a multiply
// feeding an add -- so there is nothing a compiler could contract into a fused
// multiply-add -- and no approximate reciprocal is used. A gate therefore
// selects the same rows whichever tier evaluated it, and test_simd proves it
// on every tier the machine has. A new kernel must keep to this: AVX-512 has
// fused multiply-add, and GCC and Clang use it without being asked.
// ---------------------------------------------------------------------------

//! The widest tier that this CPU, its operating system and this build can run.
/*! The OS counts as much as the CPU: where it does not save the wide registers
    (XCR0 says which it does), the first instruction that uses them traps. */
inline int widest_tier() {
#if PTOLIB_SIMD_TOP > PTOLIB_SIMD_BASE
    static const int widest = [] {
        unsigned eax = 0, ebx = 0, ecx = 0, edx = 0;
        if (!__get_cpuid(1, &eax, &ebx, &ecx, &edx)) return PTOLIB_SIMD_BASE;
        if (!(ecx & (1u << 27)) || !(ecx & (1u << 28))) return PTOLIB_SIMD_BASE;   // OSXSAVE, AVX
        unsigned xcr0 = 0, xcr0_hi = 0;
        __asm__ volatile("xgetbv" : "=a"(xcr0), "=d"(xcr0_hi) : "c"(0));
        if ((xcr0 & 0x06u) != 0x06u) return PTOLIB_SIMD_BASE;                      // XMM, YMM state
        int tier = 2;
        if (__get_cpuid_count(7, 0, &eax, &ebx, &ecx, &edx)) {
            const unsigned f_dq_bw_vl = (1u << 16) | (1u << 17) | (1u << 30) | (1u << 31);
            if (ebx & (1u << 5)) tier = 3;                                         // AVX2
            if (tier == 3 && (ebx & f_dq_bw_vl) == f_dq_bw_vl &&
                (xcr0 & 0xE0u) == 0xE0u) tier = 4;                                 // mask, ZMM state
        }
        return std::max(PTOLIB_SIMD_BASE, std::min(tier, PTOLIB_SIMD_TOP));
    }();
    return widest;
#else
    return PTOLIB_SIMD_BASE;
#endif
}

//! Whether 1/v is exact, so a divide may become a multiply.
/*! The reciprocal trick is worth real time -- division is the slowest
    arithmetic instruction on every machine this runs on -- but it is not
    exact, and a gate compares a computed value against a boundary where one
    ulp flips a row. So it is taken only where it changes nothing: a power of
    two, whose reciprocal is another power of two. */
template <typename T>
inline bool reciprocal_is_exact(T v) {
    if (!(v == v) || v == T(0)) return false;
    int e = 0;
    const T m = static_cast<T>(std::frexp(static_cast<double>(v), &e));
    if (m != T(0.5) && m != T(-0.5)) return false;
    // Denormal or huge: the reciprocal itself may not be representable.
    const T r = T(1) / v;
    return r == r && r != T(0) && std::isfinite(static_cast<double>(r));
}

//! The unary functions that are libm calls whatever the tier.
template <typename T>
inline void fun_libm(int f, T* __restrict a, std::size_t n) {
    switch (f) {
        case F_EXP: for (std::size_t i = 0; i < n; ++i) a[i] = std::exp(a[i]); break;
        case F_LOG: for (std::size_t i = 0; i < n; ++i) a[i] = std::log(a[i]); break;
        case F_LOG10: for (std::size_t i = 0; i < n; ++i) a[i] = std::log10(a[i]); break;
        case F_SIN: for (std::size_t i = 0; i < n; ++i) a[i] = std::sin(a[i]); break;
        case F_COS: for (std::size_t i = 0; i < n; ++i) a[i] = std::cos(a[i]); break;
        case F_TAN: for (std::size_t i = 0; i < n; ++i) a[i] = std::tan(a[i]); break;
        case F_FLOOR: for (std::size_t i = 0; i < n; ++i) a[i] = std::floor(a[i]); break;
        case F_CEIL: for (std::size_t i = 0; i < n; ++i) a[i] = std::ceil(a[i]); break;
        case F_ROUND: for (std::size_t i = 0; i < n; ++i) a[i] = std::nearbyint(a[i]); break;
        case F_TRUNC: for (std::size_t i = 0; i < n; ++i) a[i] = std::trunc(a[i]); break;
        case F_SIGN: for (std::size_t i = 0; i < n; ++i) {
            const T v = a[i];
            a[i] = (v > T(0)) ? T(1) : ((v < T(0)) ? T(-1) : (v != v ? v : T(0)));
        } break;
        case F_ASIN: for (std::size_t i = 0; i < n; ++i) a[i] = std::asin(a[i]); break;
        case F_ACOS: for (std::size_t i = 0; i < n; ++i) a[i] = std::acos(a[i]); break;
        case F_ATAN: for (std::size_t i = 0; i < n; ++i) a[i] = std::atan(a[i]); break;
        case F_SINH: for (std::size_t i = 0; i < n; ++i) a[i] = std::sinh(a[i]); break;
        case F_COSH: for (std::size_t i = 0; i < n; ++i) a[i] = std::cosh(a[i]); break;
        case F_TANH: for (std::size_t i = 0; i < n; ++i) a[i] = std::tanh(a[i]); break;
        case F_LOG2: for (std::size_t i = 0; i < n; ++i) a[i] = std::log2(a[i]); break;
        case F_EXPM1: for (std::size_t i = 0; i < n; ++i) a[i] = std::expm1(a[i]); break;
        case F_LOG1P: for (std::size_t i = 0; i < n; ++i) a[i] = std::log1p(a[i]); break;
        case F_DEG2RAD:
            for (std::size_t i = 0; i < n; ++i) a[i] = a[i] * T(3.14159265358979323846 / 180.0);
            break;
        case F_RAD2DEG:
            for (std::size_t i = 0; i < n; ++i) a[i] = a[i] * T(180.0 / 3.14159265358979323846);
            break;
        case F_ERF: for (std::size_t i = 0; i < n; ++i) a[i] = std::erf(a[i]); break;
        case F_ERFC: for (std::size_t i = 0; i < n; ++i) a[i] = std::erfc(a[i]); break;
        case F_FRAC: for (std::size_t i = 0; i < n; ++i) a[i] = a[i] - std::trunc(a[i]); break;
        default: break;
    }
}

//! The binary functions. All libm or NaN-propagating min/max, so one body
//! serves every tier.
template <typename T>
inline void apply_fun2(int f, T* __restrict a, const T* __restrict b, std::size_t n) {
    switch (f) {
        case F_POW2: for (std::size_t i = 0; i < n; ++i) a[i] = std::pow(a[i], b[i]); break;
        case F_MIN2: for (std::size_t i = 0; i < n; ++i) a[i] = numpy_min(a[i], b[i]); break;
        case F_ATAN2: for (std::size_t i = 0; i < n; ++i) a[i] = std::atan2(a[i], b[i]); break;
        case F_HYPOT: for (std::size_t i = 0; i < n; ++i) a[i] = std::hypot(a[i], b[i]); break;
        case F_ROOT:
            for (std::size_t i = 0; i < n; ++i) a[i] = std::pow(a[i], T(1) / b[i]);
            break;
        case F_LOGN:
            for (std::size_t i = 0; i < n; ++i) a[i] = std::log(a[i]) / std::log(b[i]);
            break;
        default: for (std::size_t i = 0; i < n; ++i) a[i] = numpy_max(a[i], b[i]);
    }
}

// For a loop that compares numbers and writes a byte per row. Left alone, Clang
// narrows every register of answers to bytes by itself, which on Intel costs
// AVX2 more than its width gains (llvm-mca, Skylake: 1.0 cycles a row, SSE2 0.5);
// 64 rows at a time it narrows them together (0.44). It is a hint: a build that
// does not vectorise (-Os, sanitizers) needs no warning.
#if defined(__clang__) && PTOLIB_SIMD_X86
#define PTOLIB_SIMD_64_ROWS _Pragma("clang loop vectorize_width(64)")
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wpass-failed"
#else
#define PTOLIB_SIMD_64_ROWS
#endif

// The kernel bodies. `Lanes<T>::sqrt_block` and `Bytes::pack64` come from the
// enclosing tier namespace; ATTR is the target attribute, empty for the base tier.
#define PTOLIB_SIMD_KERNELS(ATTR)                                                        \
    template <typename T, typename S>                                                     \
    ATTR inline void convert(const S* __restrict src, std::size_t n, T* __restrict dst) { \
        for (std::size_t i = 0; i < n; ++i) dst[i] = static_cast<T>(src[i]);              \
    }                                                                                     \
    /* One block of a column, in the working type. */                                     \
    template <typename T>                                                                 \
    ATTR inline void load(const ExprColumn& c, std::size_t base, std::size_t len, T* __restrict dst) { \
        switch (c.type) {                                                                 \
            case ExprScalarType::Float64:                                                 \
                convert(static_cast<const double*>(c.data) + base, len, dst); break;      \
            case ExprScalarType::Float32:                                                 \
                convert(static_cast<const float*>(c.data) + base, len, dst); break;       \
            case ExprScalarType::Int64:                                                   \
                convert(static_cast<const std::int64_t*>(c.data) + base, len, dst); break; \
            case ExprScalarType::Int32:                                                   \
                convert(static_cast<const std::int32_t*>(c.data) + base, len, dst); break; \
            case ExprScalarType::Int16:                                                   \
                convert(static_cast<const std::int16_t*>(c.data) + base, len, dst); break; \
            case ExprScalarType::Int8:                                                    \
                convert(static_cast<const std::int8_t*>(c.data) + base, len, dst); break; \
            case ExprScalarType::UInt64:                                                  \
                convert(static_cast<const std::uint64_t*>(c.data) + base, len, dst); break; \
            case ExprScalarType::UInt32:                                                  \
                convert(static_cast<const std::uint32_t*>(c.data) + base, len, dst); break; \
            case ExprScalarType::UInt16:                                                  \
                convert(static_cast<const std::uint16_t*>(c.data) + base, len, dst); break; \
            default:                                                                      \
                convert(static_cast<const std::uint8_t*>(c.data) + base, len, dst); break; \
        }                                                                                 \
    }                                                                                     \
    /* a op= b, over the block. Comparisons and the boolean operators never    */         \
    /* arrive here: they are answered on the byte stack.                       */         \
    template <typename T>                                                                 \
    ATTR inline void bin(int op, T* __restrict a, const T* __restrict b, std::size_t n) { \
        switch (op) {                                                                     \
            case B_ADD: for (std::size_t i = 0; i < n; ++i) a[i] += b[i]; break;          \
            case B_SUB: for (std::size_t i = 0; i < n; ++i) a[i] -= b[i]; break;          \
            case B_MUL: for (std::size_t i = 0; i < n; ++i) a[i] *= b[i]; break;          \
            case B_DIV: for (std::size_t i = 0; i < n; ++i) a[i] /= b[i]; break;          \
            default: for (std::size_t i = 0; i < n; ++i) a[i] = std::pow(a[i], b[i]);     \
        }                                                                                 \
    }                                                                                     \
    /* a op= v, against one broadcast value. A scalar parameter never becomes  */         \
    /* an array, which is where a column of a million rows used to be written  */         \
    /* out once per scalar operand.                                             */         \
    template <typename T>                                                                 \
    ATTR inline void bin_s(int op, T* __restrict a, T v, std::size_t n) {                 \
        if (op == B_SUB) { op = B_ADD; v = static_cast<T>(-v); }                          \
        if (op == B_DIV && reciprocal_is_exact(v)) { op = B_MUL; v = static_cast<T>(T(1) / v); } \
        switch (op) {                                                                     \
            case B_ADD: for (std::size_t i = 0; i < n; ++i) a[i] += v; break;             \
            case B_MUL: for (std::size_t i = 0; i < n; ++i) a[i] *= v; break;             \
            default: for (std::size_t i = 0; i < n; ++i) a[i] /= v;                       \
        }                                                                                 \
    }                                                                                     \
    /* dst = v op src, written straight to its destination slot. The obvious   */         \
    /* form -- compute in the right-hand slot, then copy it down to the left -- */         \
    /* costs an extra read and write of the whole block per operation.         */         \
    template <typename T>                                                                 \
    ATTR inline void bin_sv(int op, T* __restrict dst, const T* __restrict src, T v, std::size_t n) { \
        switch (op) {                                                                     \
            case B_ADD: for (std::size_t i = 0; i < n; ++i) dst[i] = src[i] + v; break;   \
            case B_SUB: for (std::size_t i = 0; i < n; ++i) dst[i] = v - src[i]; break;   \
            case B_MUL: for (std::size_t i = 0; i < n; ++i) dst[i] = src[i] * v; break;   \
            default: for (std::size_t i = 0; i < n; ++i) dst[i] = v / src[i];             \
        }                                                                                 \
    }                                                                                     \
    /* x ** c for the exponents that are one or two IEEE operations, and pow   */         \
    /* for the rest. A Newton-Raphson reciprocal was tried and measured no     */         \
    /* faster: the per-lane guards for zero and non-finite inputs cost as much */         \
    /* as the division.                                                         */         \
    template <typename T>                                                                 \
    ATTR inline void powc(double c, T* __restrict a, std::size_t n) {                     \
        if (c == -1.0) {                                                                  \
            for (std::size_t i = 0; i < n; ++i) a[i] = T(1) / a[i];                       \
        } else if (c == 0.5) {                                                            \
            Lanes<T>::sqrt_block(a, n);                                                   \
        } else if (c == -0.5) {                                                           \
            Lanes<T>::sqrt_block(a, n);                                                   \
            for (std::size_t i = 0; i < n; ++i) a[i] = T(1) / a[i];                       \
        } else if (c == 2.0) {                                                            \
            for (std::size_t i = 0; i < n; ++i) a[i] = a[i] * a[i];                       \
        } else if (c == 3.0) {                                                            \
            for (std::size_t i = 0; i < n; ++i) a[i] = a[i] * a[i] * a[i];                \
        } else if (c == -2.0) {                                                           \
            for (std::size_t i = 0; i < n; ++i) a[i] = T(1) / (a[i] * a[i]);              \
        } else if (c == 1.0) {                                                            \
            /* nothing to do */                                                           \
        } else {                                                                          \
            const T e = static_cast<T>(c);                                                \
            for (std::size_t i = 0; i < n; ++i) a[i] = std::pow(a[i], e);                 \
        }                                                                                 \
    }                                                                                     \
    /* The unary functions with a lane-wise form; everything else is libm.     */         \
    template <typename T>                                                                 \
    ATTR inline void fun(int f, T* __restrict a, std::size_t n) {                         \
        switch (f) {                                                                      \
            case F_NEG: for (std::size_t i = 0; i < n; ++i) a[i] = -a[i]; break;          \
            case F_ABS: for (std::size_t i = 0; i < n; ++i) a[i] = std::fabs(a[i]); break; \
            case F_SQRT: Lanes<T>::sqrt_block(a, n); break;                               \
            default: fun_libm(f, a, n);                                                   \
        }                                                                                 \
    }                                                                                     \
    /* Comparisons, branchless, writing one BYTE per row rather than a double. */         \
    /* Carrying a gate's result as an 8-byte value costs eight times the       */         \
    /* memory traffic of the byte numpy uses.                                  */         \
    template <typename T>                                                                 \
    ATTR inline void cmp(int op, const T* __restrict a, const T* __restrict b,            \
                         unsigned char* __restrict out, std::size_t n) {                  \
        switch (op) {                                                                     \
            case B_LT: PTOLIB_SIMD_64_ROWS for (std::size_t i = 0; i < n; ++i) out[i] = a[i] < b[i] ? 1 : 0; break; \
            case B_LE: PTOLIB_SIMD_64_ROWS for (std::size_t i = 0; i < n; ++i) out[i] = a[i] <= b[i] ? 1 : 0; break; \
            case B_GT: PTOLIB_SIMD_64_ROWS for (std::size_t i = 0; i < n; ++i) out[i] = a[i] > b[i] ? 1 : 0; break; \
            case B_GE: PTOLIB_SIMD_64_ROWS for (std::size_t i = 0; i < n; ++i) out[i] = a[i] >= b[i] ? 1 : 0; break; \
            case B_EQ: PTOLIB_SIMD_64_ROWS for (std::size_t i = 0; i < n; ++i) out[i] = a[i] == b[i] ? 1 : 0; break; \
            default: PTOLIB_SIMD_64_ROWS for (std::size_t i = 0; i < n; ++i) out[i] = a[i] != b[i] ? 1 : 0; \
        }                                                                                 \
    }                                                                                     \
    ATTR inline void bcombine(int op, unsigned char* __restrict a,                        \
                              const unsigned char* __restrict b, std::size_t n) {         \
        if (op == B_AND) {                                                                \
            for (std::size_t i = 0; i < n; ++i) a[i] = static_cast<unsigned char>(a[i] & b[i]); \
        } else {                                                                          \
            for (std::size_t i = 0; i < n; ++i) a[i] = static_cast<unsigned char>(a[i] | b[i]); \
        }                                                                                 \
    }                                                                                     \
    ATTR inline void bnot(unsigned char* __restrict a, std::size_t n) {                   \
        for (std::size_t i = 0; i < n; ++i) a[i] = a[i] ? 0 : 1;                          \
    }                                                                                     \
    /* Which values lie between two bounds, each open or closed. `nan_in` is   */         \
    /* the answer for a NaN, which fails every comparison.                     */         \
    template <typename T>                                                                 \
    ATTR inline void within(const T* __restrict v, T lo, T hi,                            \
                            bool lo_closed, bool hi_closed, bool nan_in,                  \
                            unsigned char* __restrict out, std::size_t n) {               \
        /* &, not &&: GCC makes a branch of && here. */                                   \
        if (lo_closed && hi_closed) {                                                     \
            PTOLIB_SIMD_64_ROWS                                                           \
            for (std::size_t i = 0; i < n; ++i) out[i] = (v[i] >= lo) & (v[i] <= hi);     \
        } else if (lo_closed) {                                                           \
            PTOLIB_SIMD_64_ROWS                                                           \
            for (std::size_t i = 0; i < n; ++i) out[i] = (v[i] >= lo) & (v[i] < hi);      \
        } else if (hi_closed) {                                                           \
            PTOLIB_SIMD_64_ROWS                                                           \
            for (std::size_t i = 0; i < n; ++i) out[i] = (v[i] > lo) & (v[i] <= hi);      \
        } else if (lo == -hi) {         /* one comparison; with infinity: is it finite */ \
            PTOLIB_SIMD_64_ROWS                                                           \
            for (std::size_t i = 0; i < n; ++i) out[i] = std::fabs(v[i]) < hi ? 1 : 0;    \
        } else {                                                                          \
            PTOLIB_SIMD_64_ROWS                                                           \
            for (std::size_t i = 0; i < n; ++i) out[i] = (v[i] > lo) & (v[i] < hi);       \
        }                                                                                 \
        if (nan_in) {                                                                     \
            PTOLIB_SIMD_64_ROWS                                                           \
            for (std::size_t i = 0; i < n; ++i) out[i] = v[i] != v[i] ? 1 : out[i];       \
        }                                                                                 \
    }                                                                                     \
    /* Pack a block of mask bytes into words, bit i of word i/64 from byte i.  */         \
    /* Bits past `len` are cleared.                                            */         \
    ATTR inline void pack(const unsigned char* __restrict src, std::size_t len,           \
                          std::uint64_t* __restrict w) {                                  \
        std::size_t k = 0;                                                                \
        for (; k + 64 <= len; k += 64) w[k >> 6] = Bytes::pack64(src + k);                \
        if (k < len) {                                                                    \
            alignas(64) unsigned char tail[64];                                           \
            std::memset(tail, 0, sizeof(tail));                                           \
            std::memcpy(tail, src + k, len - k);                                          \
            w[k >> 6] = Bytes::pack64(tail);                                              \
        }                                                                                 \
    }

// -- the two intrinsics each tier supplies -----------------------------------
//
// sqrt_block: the square root over a block, lane-wise. pack64: 64 bytes to a
// word, bit k set where byte k is non-zero. Everything else is a plain loop.

struct ScalarBytes {
    static std::uint64_t pack64(const unsigned char* b) {
        std::uint64_t r = 0;
        for (int k = 0; k < 8; ++k) {
            std::uint64_t v;
            std::memcpy(&v, b + 8 * k, 8);
            r |= detail::pack8(v) << (8 * k);
        }
        return r;
    }
};
template <typename T> struct ScalarLanes {
    static void sqrt_block(T* __restrict a, std::size_t n) {
        for (std::size_t i = 0; i < n; ++i) a[i] = std::sqrt(a[i]);
    }
};

#if PTOLIB_SIMD_BASE > 0
struct Sse2Bytes {
    static std::uint64_t pack64(const unsigned char* b) {
        const __m128i zero = _mm_setzero_si128();
        std::uint64_t r = 0;
        for (int k = 0; k < 4; ++k) {
            const __m128i v = _mm_loadu_si128(reinterpret_cast<const __m128i*>(b + 16 * k));
            const unsigned z = static_cast<unsigned>(_mm_movemask_epi8(_mm_cmpeq_epi8(v, zero)));
            r |= static_cast<std::uint64_t>(~z & 0xFFFFu) << (16 * k);
        }
        return r;
    }
};
template <typename T> struct Sse2Lanes;
template <> struct Sse2Lanes<double> {
    static void sqrt_block(double* __restrict a, std::size_t n) {
        std::size_t i = 0;
        for (; i + 2 <= n; i += 2) _mm_storeu_pd(a + i, _mm_sqrt_pd(_mm_loadu_pd(a + i)));
        for (; i < n; ++i) a[i] = std::sqrt(a[i]);
    }
};
template <> struct Sse2Lanes<float> {
    static void sqrt_block(float* __restrict a, std::size_t n) {
        std::size_t i = 0;
        for (; i + 4 <= n; i += 4) _mm_storeu_ps(a + i, _mm_sqrt_ps(_mm_loadu_ps(a + i)));
        for (; i < n; ++i) a[i] = std::sqrt(a[i]);
    }
};
#endif

#if PTOLIB_SIMD_TOP >= 2
template <typename T> struct AvxLanes;
template <> struct AvxLanes<double> {
    PTOLIB_TARGET_AVX static void sqrt_block(double* __restrict a, std::size_t n) {
        std::size_t i = 0;
        for (; i + 4 <= n; i += 4) _mm256_storeu_pd(a + i, _mm256_sqrt_pd(_mm256_loadu_pd(a + i)));
        for (; i < n; ++i) a[i] = std::sqrt(a[i]);
    }
};
template <> struct AvxLanes<float> {
    PTOLIB_TARGET_AVX static void sqrt_block(float* __restrict a, std::size_t n) {
        std::size_t i = 0;
        for (; i + 8 <= n; i += 8) _mm256_storeu_ps(a + i, _mm256_sqrt_ps(_mm256_loadu_ps(a + i)));
        for (; i < n; ++i) a[i] = std::sqrt(a[i]);
    }
};
#endif

#if PTOLIB_SIMD_TOP >= 3
struct Avx2Bytes {
    PTOLIB_TARGET_AVX2 static std::uint64_t pack64(const unsigned char* b) {
        const __m256i zero = _mm256_setzero_si256();
        const __m256i lo = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(b));
        const __m256i hi = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(b + 32));
        const unsigned zl = static_cast<unsigned>(_mm256_movemask_epi8(_mm256_cmpeq_epi8(lo, zero)));
        const unsigned zh = static_cast<unsigned>(_mm256_movemask_epi8(_mm256_cmpeq_epi8(hi, zero)));
        return static_cast<std::uint64_t>(~zl) | (static_cast<std::uint64_t>(~zh) << 32);
    }
};
#endif

#if PTOLIB_SIMD_TOP >= 4
struct Avx512Bytes {
    PTOLIB_TARGET_AVX512 static std::uint64_t pack64(const unsigned char* b) {
        const __m512i v = _mm512_loadu_si512(b);
        return _mm512_test_epi8_mask(v, v);
    }
};
#endif

#if PTOLIB_SIMD_NEON
struct NeonBytes {
    // 64 bytes to 64 bits in four pairwise adds: each byte is masked to the
    // weight of its position within its eight, and three levels of `addp`
    // sum the eights into bytes of the result, in order. Measured at six
    // times the branch-free scalar form and at 1.6 times the horizontal-add
    // form it replaced.
    static std::uint64_t pack64(const unsigned char* b) {
        static const uint8_t kWeights[16] = {1, 2, 4, 8, 16, 32, 64, 128,
                                             1, 2, 4, 8, 16, 32, 64, 128};
        const uint8x16_t w = vld1q_u8(kWeights);
        const uint8x16_t v0 = vld1q_u8(b), v1 = vld1q_u8(b + 16);
        const uint8x16_t v2 = vld1q_u8(b + 32), v3 = vld1q_u8(b + 48);
        const uint8x16_t m0 = vandq_u8(vtstq_u8(v0, v0), w);
        const uint8x16_t m1 = vandq_u8(vtstq_u8(v1, v1), w);
        const uint8x16_t m2 = vandq_u8(vtstq_u8(v2, v2), w);
        const uint8x16_t m3 = vandq_u8(vtstq_u8(v3, v3), w);
        const uint8x16_t t = vpaddq_u8(vpaddq_u8(m0, m1), vpaddq_u8(m2, m3));
        const uint8x16_t u = vpaddq_u8(t, t);
        return vgetq_lane_u64(vreinterpretq_u64_u8(u), 0);
    }
};
template <typename T> struct NeonLanes;
template <> struct NeonLanes<double> {
    static void sqrt_block(double* __restrict a, std::size_t n) {
        std::size_t i = 0;
        for (; i + 2 <= n; i += 2) vst1q_f64(a + i, vsqrtq_f64(vld1q_f64(a + i)));
        for (; i < n; ++i) a[i] = std::sqrt(a[i]);
    }
};
template <> struct NeonLanes<float> {
    static void sqrt_block(float* __restrict a, std::size_t n) {
        std::size_t i = 0;
        for (; i + 4 <= n; i += 4) vst1q_f32(a + i, vsqrtq_f32(vld1q_f32(a + i)));
        for (; i < n; ++i) a[i] = std::sqrt(a[i]);
    }
};
#endif

// -- the base tier: what the whole file was compiled for ----------------------
namespace tier_base {
#if PTOLIB_SIMD_BASE >= 2
template <typename T> struct Lanes : AvxLanes<T> {};
#elif PTOLIB_SIMD_BASE == 1
template <typename T> struct Lanes : Sse2Lanes<T> {};
#elif PTOLIB_SIMD_NEON
template <typename T> struct Lanes : NeonLanes<T> {};
#else
template <typename T> struct Lanes : ScalarLanes<T> {};
#endif
#if PTOLIB_SIMD_BASE == 4
typedef Avx512Bytes Bytes;
#elif PTOLIB_SIMD_BASE == 3
typedef Avx2Bytes Bytes;
#elif PTOLIB_SIMD_BASE >= 1
typedef Sse2Bytes Bytes;
#elif PTOLIB_SIMD_NEON
typedef NeonBytes Bytes;
#else
typedef ScalarBytes Bytes;
#endif
PTOLIB_SIMD_KERNELS()
}  // namespace tier_base

// -- the tiers above it, reached at run time on the CPUs that have them -------
//
// A 512-bit square root is no faster per value than two of 256 bits, so
// AvxLanes serves all three.
#if PTOLIB_SIMD_BASE < 2 && PTOLIB_SIMD_TOP >= 2
namespace tier_avx {
template <typename T> struct Lanes : AvxLanes<T> {};
typedef Sse2Bytes Bytes;
PTOLIB_SIMD_KERNELS(PTOLIB_TARGET_AVX)
}  // namespace tier_avx
#endif
#if PTOLIB_SIMD_BASE < 3 && PTOLIB_SIMD_TOP >= 3
namespace tier_avx2 {
template <typename T> struct Lanes : AvxLanes<T> {};
typedef Avx2Bytes Bytes;
PTOLIB_SIMD_KERNELS(PTOLIB_TARGET_AVX2)
}  // namespace tier_avx2
#endif
#if PTOLIB_SIMD_BASE < 4 && PTOLIB_SIMD_TOP >= 4
namespace tier_avx512 {
template <typename T> struct Lanes : AvxLanes<T> {};
typedef Avx512Bytes Bytes;
PTOLIB_SIMD_KERNELS(PTOLIB_TARGET_AVX512)
}  // namespace tier_avx512
#endif

#undef PTOLIB_SIMD_KERNELS
#undef PTOLIB_SIMD_64_ROWS
#if defined(__clang__) && PTOLIB_SIMD_X86
#pragma clang diagnostic pop
#endif

// -- the table the block loop calls through ----------------------------------
template <typename T>
struct KernelTable {
    void (*load)(const ExprColumn&, std::size_t, std::size_t, T*);
    void (*bin)(int, T*, const T*, std::size_t);
    void (*bin_s)(int, T*, T, std::size_t);
    void (*bin_sv)(int, T*, const T*, T, std::size_t);
    void (*powc)(double, T*, std::size_t);
    void (*fun)(int, T*, std::size_t);
    void (*cmp)(int, const T*, const T*, unsigned char*, std::size_t);
    void (*bcombine)(int, unsigned char*, const unsigned char*, std::size_t);
    void (*bnot)(unsigned char*, std::size_t);
    void (*within)(const T*, T, T, bool, bool, bool, unsigned char*, std::size_t);
    void (*pack)(const unsigned char*, std::size_t, std::uint64_t*);
};

#define PTOLIB_SIMD_TABLE(NS)                                                             \
    template <typename T> KernelTable<T> table_##NS() {                                   \
        KernelTable<T> k;                                                                 \
        k.load = &NS::load<T>;                                                            \
        k.bin = &NS::bin<T>; k.bin_s = &NS::bin_s<T>; k.bin_sv = &NS::bin_sv<T>;          \
        k.powc = &NS::powc<T>; k.fun = &NS::fun<T>; k.cmp = &NS::cmp<T>;                  \
        k.bcombine = &NS::bcombine; k.bnot = &NS::bnot;                                   \
        k.within = &NS::within<T>; k.pack = &NS::pack;                                    \
        return k;                                                                         \
    }
PTOLIB_SIMD_TABLE(tier_base)
#if PTOLIB_SIMD_BASE < 2 && PTOLIB_SIMD_TOP >= 2
PTOLIB_SIMD_TABLE(tier_avx)
#endif
#if PTOLIB_SIMD_BASE < 3 && PTOLIB_SIMD_TOP >= 3
PTOLIB_SIMD_TABLE(tier_avx2)
#endif
#if PTOLIB_SIMD_BASE < 4 && PTOLIB_SIMD_TOP >= 4
PTOLIB_SIMD_TABLE(tier_avx512)
#endif
#undef PTOLIB_SIMD_TABLE

inline const char* tier_name(int id) {
#if PTOLIB_SIMD_NEON
    (void) id;
    return "neon";
#else
    static const char* const names[] = {"scalar", "sse2", "avx", "avx2", "avx512"};
    return names[id];
#endif
}

//! The tier in use: -1 until the first evaluation or the first set_simd_tier.
std::atomic<int> g_simd_tier(-1);

inline int current_tier() {
    int id = g_simd_tier.load(std::memory_order_relaxed);
    if (id < 0) {
        id = widest_tier();
        g_simd_tier.store(id, std::memory_order_relaxed);
    }
    return id;
}

template <typename T>
inline KernelTable<T> kernels_for(int id) {
#if PTOLIB_SIMD_BASE < 2 && PTOLIB_SIMD_TOP >= 2
    if (id == 2) return table_tier_avx<T>();
#endif
#if PTOLIB_SIMD_BASE < 3 && PTOLIB_SIMD_TOP >= 3
    if (id == 3) return table_tier_avx2<T>();
#endif
#if PTOLIB_SIMD_BASE < 4 && PTOLIB_SIMD_TOP >= 4
    if (id == 4) return table_tier_avx512<T>();
#endif
    (void) id;
    return table_tier_base<T>();
}

}  // namespace

const char* simd_tier() { return tier_name(current_tier()); }

bool set_simd_tier(const char* name) {
    if (name == nullptr) return false;
    for (int id = PTOLIB_SIMD_BASE; id <= widest_tier(); ++id) {
        if (std::strcmp(name, tier_name(id)) != 0) continue;
        g_simd_tier.store(id, std::memory_order_relaxed);
        return true;
    }
    return false;
}

namespace {

//! A bound for values of type T that divides them as `b` does: the next T above
//! or below it, where T cannot hold it.
template <typename T>
inline T bound_as(double b, bool above) {
    T t = static_cast<T>(b);
    const T inf = std::numeric_limits<T>::infinity();
    if (above ? t < b : t > b) t = std::nextafter(t, above ? inf : -inf);
    return t;
}

//! The interval test over a column, evaluated in type T. T must hold every
//! value of the column.
template <typename T>
void scan_interval(const Column& c, std::size_t n, double lo, double hi, bool lo_closed,
                   bool hi_closed, bool nan_in, std::uint64_t* words) {
    const KernelTable<T> k = kernels_for<T>(current_tier());
    const T low = bound_as<T>(lo, lo_closed), high = bound_as<T>(hi, !hi_closed);
    ExprColumn ec;
    ec.data = c.data_ptr();
    ec.type = expr_type_of(c.type());
    const bool in_place = c.type() == (sizeof(T) == 8 ? ColumnType::Float64 : ColumnType::Float32);
    T values[kBlock];
    unsigned char hits[kBlock];
    for (std::size_t base = 0; base < n; base += kBlock) {
        const std::size_t len = std::min(kBlock, n - base);
        const T* v = values;
        if (in_place) v = static_cast<const T*>(ec.data) + base;
        else if (engine_readable(c.type())) k.load(ec, base, len, values);
        else for (std::size_t i = 0; i < len; ++i) values[i] = static_cast<T>(c.value_at(base + i));
        k.within(v, low, high, lo_closed, hi_closed, nan_in, hits, len);
        k.pack(hits, len, words + base / 64);
    }
}

}  // namespace

BitMask DataStore::interval_mask(const Column& c, double lo, double hi, bool lo_closed,
                                 bool hi_closed, bool missing_in) const {
    BitMask m(n_rows_, false);
    const std::size_t n = std::min(n_rows_, c.size());
    switch (c.type()) {
        case ColumnType::Float32: case ColumnType::Int16: case ColumnType::Int8:
        case ColumnType::UInt16: case ColumnType::UInt8: case ColumnType::Bool:
            scan_interval<float>(c, n, lo, hi, lo_closed, hi_closed, missing_in, m.words());
            break;
        default:
            scan_interval<double>(c, n, lo, hi, lo_closed, hi_closed, missing_in, m.words());
    }
    if (c.has_missing()) {
        if (missing_in) {
            // Whatever the buffer holds for these rows, they pass.
            BitMask missing = c.validity();
            missing.invert();
            m.or_with(missing);
        } else {
            m.and_with(c.validity());
        }
    }
    return m;
}

namespace {

// ---------------------------------------------------------------------------
// Reading a column into a block, converting as it goes
//
// The alternative -- widening every referenced column into a full-length double
// buffer before evaluating -- costs a pass over memory and n extra doubles per
// column. A block load has to copy anyway, so converting inside that copy is
// free.
// ---------------------------------------------------------------------------

template <typename T, typename S>
inline void convert_block(const S* src, std::size_t n, T* dst) {
    for (std::size_t i = 0; i < n; ++i) dst[i] = static_cast<T>(src[i]);
}

inline void convert_block(const double* src, std::size_t n, double* dst) {
    std::memcpy(dst, src, n * sizeof(double));
}

inline void convert_block(const float* src, std::size_t n, float* dst) {
    std::memcpy(dst, src, n * sizeof(float));
}

template <typename T>
inline void load_block(const ExprColumn& c, std::size_t base, std::size_t len, T* dst) {
    switch (c.type) {
        case ExprScalarType::Float64:
            convert_block(static_cast<const double*>(c.data) + base, len, dst); break;
        case ExprScalarType::Float32:
            convert_block(static_cast<const float*>(c.data) + base, len, dst); break;
        case ExprScalarType::Int64:
            convert_block(static_cast<const std::int64_t*>(c.data) + base, len, dst); break;
        case ExprScalarType::Int32:
            convert_block(static_cast<const std::int32_t*>(c.data) + base, len, dst); break;
        case ExprScalarType::Int16:
            convert_block(static_cast<const std::int16_t*>(c.data) + base, len, dst); break;
        case ExprScalarType::Int8:
            convert_block(static_cast<const std::int8_t*>(c.data) + base, len, dst); break;
        case ExprScalarType::UInt64:
            convert_block(static_cast<const std::uint64_t*>(c.data) + base, len, dst); break;
        case ExprScalarType::UInt32:
            convert_block(static_cast<const std::uint32_t*>(c.data) + base, len, dst); break;
        case ExprScalarType::UInt16:
            convert_block(static_cast<const std::uint16_t*>(c.data) + base, len, dst); break;
        default:
            convert_block(static_cast<const std::uint8_t*>(c.data) + base, len, dst); break;
    }
}

template <typename T>
inline T broadcast_value(const ExprColumn& c) {
    T v = T(0);
    load_block(c, 0, 1, &v);
    return v;
}

}  // namespace

// ---------------------------------------------------------------------------
// Compilation
// ---------------------------------------------------------------------------

std::string ExpressionEngine::normalise(const std::string& s) {
    std::string out;
    out.reserve(s.size());
    for (std::size_t i = 0; i < s.size(); ++i) {
        const char c = s[i];
        const char next = (i + 1 < s.size()) ? s[i + 1] : '\0';
        if (c == '*' && next == '*') {
            out.push_back('^');
            ++i;
        } else if (c == '&') {
            out += " and ";
            if (next == '&') ++i;
        } else if (c == '|') {
            out += " or ";
            if (next == '|') ++i;
        } else if (c == '~') {
            out += " not ";
        } else {
            out.push_back(c);
        }
    }
    return out;
}

std::vector<std::string> ExpressionEngine::free_variables(const std::string& s) {
    std::vector<std::string> names;
    std::size_t i = 0;
    while (i < s.size()) {
        const char c = s[i];
        if (std::isalpha(static_cast<unsigned char>(c)) || c == '_') {
            std::size_t j = i;
            while (j < s.size() &&
                   (std::isalnum(static_cast<unsigned char>(s[j])) || s[j] == '_')) {
                ++j;
            }
            const std::string name = s.substr(i, j - i);
            std::size_t k = j;
            while (k < s.size() && std::isspace(static_cast<unsigned char>(s[k]))) ++k;
            const bool is_call = (k < s.size() && s[k] == '(');
            if (!is_call && !is_reserved(name) &&
                std::find(names.begin(), names.end(), name) == names.end()) {
                names.push_back(name);
            }
            i = j;
        } else if (std::isdigit(static_cast<unsigned char>(c))) {
            // Skip a number whole, so the 'e' of 1e-3 is never taken for a name.
            std::size_t j = i;
            while (j < s.size() &&
                   (std::isdigit(static_cast<unsigned char>(s[j])) || s[j] == '.')) {
                ++j;
            }
            if (j < s.size() && (s[j] == 'e' || s[j] == 'E')) {
                std::size_t k = j + 1;
                if (k < s.size() && (s[k] == '+' || s[k] == '-')) ++k;
                if (k < s.size() && std::isdigit(static_cast<unsigned char>(s[k]))) {
                    j = k;
                    while (j < s.size() &&
                           std::isdigit(static_cast<unsigned char>(s[j]))) {
                        ++j;
                    }
                }
            }
            i = j;
        } else {
            ++i;
        }
    }
    return names;
}

bool ExpressionEngine::compile(const std::string& expression) {
    program_.clear();
    program_depth_ = 0;
    program_cache_size_ = 0;
    expression_ = expression;
    normalised_ = normalise(expression);
    variables_ = free_variables(normalised_);
    if (!compile_program(normalised_)) {
        program_.clear();
        program_depth_ = 0;
        program_cache_size_ = 0;
        return false;
    }
    return true;
}

bool ExpressionEngine::compile_program(const std::string& normalised) {
    program_.clear();
    program_cache_size_ = 0;
    std::vector<Token> tokens;
    if (!tokenize(normalised, &tokens)) return false;
    if (tokens.empty()) return false;

    std::vector<std::pair<bool, int> > stack;  // (is_function, id); '(' is (false,-1)
    auto emit = [this](int kind, double value, int index) {
        VecOp o; o.kind = kind; o.value = value; o.index = index;
        program_.push_back(o);
    };

    for (std::size_t i = 0; i < tokens.size(); ++i) {
        const Token& t = tokens[i];
        if (t.kind == 0) {
            emit(OP_CONST, t.number, 0);
        } else if (t.kind == 1) {
            const bool is_call = (i + 1 < tokens.size() && tokens[i + 1].kind == 3);
            if (is_call) {
                const int f = function_id(t.name);
                if (f < 0) return false;
                stack.push_back(std::make_pair(true, f));
            } else if (t.name == "pi") {
                emit(OP_CONST, 3.14159265358979323846, 0);
            } else if (t.name == "e") {
                emit(OP_CONST, 2.71828182845904523536, 0);
            } else {
                std::vector<std::string>::const_iterator it =
                    std::find(variables_.begin(), variables_.end(), t.name);
                if (it == variables_.end()) return false;
                emit(OP_VAR, 0.0, static_cast<int>(it - variables_.begin()));
            }
        } else if (t.kind == 2) {
            if (t.unary) {
                if (t.name == "not") stack.push_back(std::make_pair(true, F_NOT));
                else if (t.op == B_SUB) stack.push_back(std::make_pair(true, F_NEG));
                continue;
            }
            while (!stack.empty()) {
                const bool is_fun = stack.back().first;
                const int top = stack.back().second;
                int p;
                if (is_fun) {
                    // Only a pending prefix operator can be a bare function on
                    // the stack; a call always pushed its '(' straight after.
                    if (top != F_NEG && top != F_NOT) break;
                    p = unary_precedence(top);
                } else {
                    if (top < 0) break;  // '('
                    p = precedence(top);
                }
                const bool higher = p > precedence(t.op);
                const bool equal_left = p == precedence(t.op) && t.op != B_POW;
                if (!(higher || equal_left)) break;
                emit(is_fun ? OP_FUN : OP_BIN, 0.0, top);
                stack.pop_back();
            }
            stack.push_back(std::make_pair(false, t.op));
        } else if (t.kind == 3) {
            stack.push_back(std::make_pair(false, -1));
        } else if (t.kind == 4) {
            bool found = false;
            while (!stack.empty()) {
                if (!stack.back().first && stack.back().second == -1) {
                    stack.pop_back(); found = true; break;
                }
                emit(stack.back().first ? OP_FUN : OP_BIN, 0.0, stack.back().second);
                stack.pop_back();
            }
            if (!found) return false;
            if (!stack.empty() && stack.back().first && stack.back().second != F_NEG) {
                emit(OP_FUN, 0.0, stack.back().second);
                stack.pop_back();
            }
        } else if (t.kind == 5) {
            while (!stack.empty() &&
                   !(!stack.back().first && stack.back().second == -1)) {
                emit(stack.back().first ? OP_FUN : OP_BIN, 0.0, stack.back().second);
                stack.pop_back();
            }
        }
        // A pending unary minus applies once its operand is complete, but not
        // before a '^': -x^2 is -(x^2), as in Python.
        if (t.kind == 0 || t.kind == 1 || t.kind == 4) {
            while (!stack.empty() && stack.back().first &&
                   (stack.back().second == F_NEG || stack.back().second == F_NOT)) {
                // 'not' takes the whole comparison to its right, so it waits.
                if (stack.back().second == F_NOT) break;
                if (i + 1 < tokens.size() && tokens[i + 1].kind == 3) break;
                if (i + 1 < tokens.size() && tokens[i + 1].kind == 2 &&
                    tokens[i + 1].op == B_POW && !tokens[i + 1].unary) break;
                emit(OP_FUN, 0.0, F_NEG);
                stack.pop_back();
            }
        }
    }
    while (!stack.empty()) {
        if (!stack.back().first && stack.back().second == -1) return false;
        emit(stack.back().first ? OP_FUN : OP_BIN, 0.0, stack.back().second);
        stack.pop_back();
    }
    if (program_.empty()) return false;

    // Fold every constant subtree, and with it "push constant, then raise to
    // it" into one instruction, so the exponent is known when the block runs
    // rather than fetched per element from a buffer.
    //
    // The fold used to look only for a bare OP_CONST under a power, which
    // missed the shape real equations are made of: `x**(-1)` parses as a
    // *negated* constant -- OP_CONST 1 then OP_FUN F_NEG -- so the exponent
    // stayed a buffer and every element paid a std::pow() call, 9.7 ns a point.
    {
        std::vector<VecOp> folded;
        folded.reserve(program_.size());
        auto is_const_at = [&folded](std::size_t back) {
            return folded.size() >= back &&
                   folded[folded.size() - back].kind == OP_CONST;
        };
        for (std::size_t i = 0; i < program_.size(); ++i) {
            const VecOp& o = program_[i];
            // `not` is left alone: folding it to a plain 1.0 or 0.0 would lose
            // the fact that its slot is a mask, which is reconciled at the
            // stack's boundaries and not here. Comparisons, below, likewise.
            if (o.kind == OP_FUN && !binary_function(o.index) && o.index != F_NOT &&
                is_const_at(1)) {
                folded.back().value = apply_scalar_fun(o.index, folded.back().value);
                continue;
            }
            if (o.kind == OP_FUN && binary_function(o.index) && is_const_at(2) &&
                is_const_at(1)) {
                const double b = folded.back().value;
                folded.pop_back();
                folded.back().value = apply_binary_scalar(o.index, folded.back().value, b);
                continue;
            }
            if (o.kind == OP_POWC && is_const_at(1)) {
                folded.back().value = std::pow(folded.back().value, o.value);
                continue;
            }
            if (o.kind == OP_BIN && o.index <= B_POW && is_const_at(2) && is_const_at(1)) {
                const double b = folded.back().value;
                folded.pop_back();
                double& a = folded.back().value;
                switch (o.index) {
                    case B_ADD: a += b; break;
                    case B_SUB: a -= b; break;
                    case B_MUL: a *= b; break;
                    case B_DIV: a /= b; break;
                    default: a = std::pow(a, b); break;
                }
                continue;
            }
            if (o.kind == OP_BIN && o.index == B_POW && is_const_at(1)) {
                const double c = folded.back().value;
                folded.pop_back();
                VecOp p; p.kind = OP_POWC; p.value = c; p.index = 0;
                folded.push_back(p);
                continue;
            }
            folded.push_back(o);
        }
        program_.swap(folded);
    }

    if (!eliminate_common_subexpressions()) return false;

    // A well-formed program leaves exactly one value, and never needs a stack
    // deeper than the buffers reserved for it.
    int depth = 0, max_depth = 0;
    for (const VecOp& o : program_) {
        if (o.kind == OP_CONST || o.kind == OP_VAR || o.kind == OP_LOADC) ++depth;
        else if (o.kind == OP_POWC || o.kind == OP_SAVE) { /* in place */ }
        else if (o.kind == OP_BIN) depth -= 1;
        else if (binary_function(o.index)) depth -= 1;
        if (depth < 1) return false;
        max_depth = std::max(max_depth, depth);
    }
    if (depth != 1) return false;
    // The block stack is depth x 512 x sizeof(T); without a cap a deeply
    // nested expression asks for unbounded scratch.
    if (max_depth > kMaxDepth) return false;
    program_depth_ = max_depth;
    return true;
}

/*!
 * \brief Compute a repeated subtree once and reuse it, where that is cheaper.
 *
 * The RPN compiler emits a subtree wherever it appears, so an equation that
 * mentions `4*D*x/w_r**2` three times evaluates it three times.
 *
 * The pass hash-conses the program into a DAG: walking the RPN with a stack of
 * node ids, a node keyed by (opcode, left id, right id) that has been seen
 * before *is* the earlier node, because the operands are pure. A node reached
 * more than once is a candidate.
 *
 * Sharing is not free -- a cached slot costs one block copy to fill and one to
 * read back -- so a candidate is only taken when recomputing it costs more than
 * that. `x/1.2` does not qualify; `exp(-x/tau)` does. Cost-blind sharing was
 * measured to be a pessimisation, which is why this is per candidate.
 *
 * \return false only for a malformed program, which the caller treats as "this
 *         evaluator cannot represent the expression".
 */
bool ExpressionEngine::eliminate_common_subexpressions() {
    program_cache_size_ = 0;
    const std::size_t n_ops = program_.size();
    if (n_ops < 4) return true;

    struct CseKey { int kind; int index; double value; int a; int b; };
    std::vector<CseKey> keys;
    std::vector<int> counts, costs;
    std::vector<int> ids(n_ops, -1), child_a(n_ops, -1), child_b(n_ops, -1);

    // What one instruction costs, in passes over a block. A hardware divide, a
    // multiply and a memcpy are all "one"; exp/log/sin and a general
    // std::pow() are a libm call per element and are not close.
    auto op_cost = [](const VecOp& o) -> int {
        if (o.kind == OP_POWC) {
            const double c = o.value;
            if (c == -1.0 || c == 0.5 || c == 1.0 || c == 2.0) return 1;
            if (c == 3.0 || c == -2.0 || c == -0.5) return 2;
            return 8;
        }
        if (o.kind == OP_BIN) return (o.index == B_POW) ? 8 : 1;
        switch (o.index) {  // OP_FUN
            case F_EXP: case F_LOG: case F_LOG10:
            case F_SIN: case F_COS: case F_TAN: case F_POW2: return 8;
            default: return 1;
        }
    };

    std::vector<int> positions;
    positions.reserve(n_ops);
    for (std::size_t i = 0; i < n_ops; ++i) {
        const VecOp& o = program_[i];
        int arity;
        if (o.kind == OP_CONST || o.kind == OP_VAR) arity = 0;
        else if (o.kind == OP_POWC) arity = 1;
        else if (o.kind == OP_BIN) arity = 2;
        else arity = binary_function(o.index) ? 2 : 1;
        if (static_cast<int>(positions.size()) < arity) return false;
        int a = -1, b = -1;
        if (arity == 2) {
            b = positions.back(); positions.pop_back();
            a = positions.back(); positions.pop_back();
        } else if (arity == 1) {
            a = positions.back(); positions.pop_back();
        }
        child_a[i] = a;
        child_b[i] = b;

        CseKey k;
        k.kind = o.kind;
        k.index = o.index;
        k.value = o.value;
        k.a = (a >= 0) ? ids[static_cast<std::size_t>(a)] : -1;
        k.b = (b >= 0) ? ids[static_cast<std::size_t>(b)] : -1;
        int found = -1;
        for (std::size_t j = 0; j < keys.size(); ++j) {
            // The constant is compared bitwise, so -0.0 is not 0.0 and a NaN is
            // only itself: two subtrees are shared when they are the same text,
            // never when they merely compare equal.
            if (keys[j].kind == k.kind && keys[j].index == k.index &&
                keys[j].a == k.a && keys[j].b == k.b &&
                std::memcmp(&keys[j].value, &k.value, sizeof(double)) == 0) {
                found = static_cast<int>(j);
                break;
            }
        }
        if (found < 0) {
            found = static_cast<int>(keys.size());
            keys.push_back(k);
            counts.push_back(0);
            int c = 0;
            if (o.kind == OP_CONST) {
                c = 0;
            } else if (o.kind == OP_VAR) {
                c = 1;  // a column enters as a copy of the block
            } else {
                c = op_cost(o);
                if (k.a >= 0) c += costs[static_cast<std::size_t>(k.a)];
                if (k.b >= 0) c += costs[static_cast<std::size_t>(k.b)];
            }
            costs.push_back(c);
        }
        ids[i] = found;
        counts[static_cast<std::size_t>(found)] += 1;
        positions.push_back(static_cast<int>(i));
    }
    if (positions.size() != 1) return false;

    std::vector<std::pair<int, int> > ranked;  // (benefit, node id)
    for (std::size_t j = 0; j < keys.size(); ++j) {
        if (counts[j] < 2 || costs[j] < 3) continue;
        ranked.push_back(std::make_pair((counts[j] - 1) * (costs[j] - 1),
                                        static_cast<int>(j)));
    }
    if (ranked.empty()) return true;
    std::sort(ranked.begin(), ranked.end(),
              [](const std::pair<int, int>& l, const std::pair<int, int>& r) {
                  return l.first > r.first;
              });
    std::vector<int> slot_of(keys.size(), -1);
    int n_cache = 0;
    for (std::size_t j = 0; j < ranked.size() && n_cache < kMaxCache; ++j) {
        slot_of[static_cast<std::size_t>(ranked[j].second)] = n_cache++;
    }

    // Re-emit in the same left-to-right post-order, replacing every occurrence
    // of a shared node after the first with a load of its slot.
    std::vector<VecOp> out;
    out.reserve(n_ops + static_cast<std::size_t>(n_cache));
    std::vector<char> saved(keys.size(), 0);
    std::vector<std::pair<int, int> > work;  // (position, visited-children?)
    work.push_back(std::make_pair(static_cast<int>(n_ops) - 1, 0));
    while (!work.empty()) {
        const int pos = work.back().first;
        const int phase = work.back().second;
        work.pop_back();
        const std::size_t id =
            static_cast<std::size_t>(ids[static_cast<std::size_t>(pos)]);
        if (phase == 0) {
            if (slot_of[id] >= 0 && saved[id]) {
                VecOp l; l.kind = OP_LOADC; l.value = 0.0; l.index = slot_of[id];
                out.push_back(l);
                continue;
            }
            work.push_back(std::make_pair(pos, 1));
            if (child_b[static_cast<std::size_t>(pos)] >= 0) {
                work.push_back(std::make_pair(child_b[static_cast<std::size_t>(pos)], 0));
            }
            if (child_a[static_cast<std::size_t>(pos)] >= 0) {
                work.push_back(std::make_pair(child_a[static_cast<std::size_t>(pos)], 0));
            }
        } else {
            out.push_back(program_[static_cast<std::size_t>(pos)]);
            if (slot_of[id] >= 0 && !saved[id]) {
                VecOp s; s.kind = OP_SAVE; s.value = 0.0; s.index = slot_of[id];
                out.push_back(s);
                saved[id] = 1;
            }
        }
    }

    // A node whose every repeat sat inside a *larger* shared node is now
    // reached once, and its store is pure cost. Drop those.
    std::vector<char> loaded(static_cast<std::size_t>(n_cache), 0);
    for (const VecOp& o : out) {
        if (o.kind == OP_LOADC) loaded[static_cast<std::size_t>(o.index)] = 1;
    }
    std::vector<VecOp> kept;
    kept.reserve(out.size());
    for (const VecOp& o : out) {
        if (o.kind == OP_SAVE && !loaded[static_cast<std::size_t>(o.index)]) continue;
        kept.push_back(o);
    }
    program_.swap(kept);
    program_cache_size_ = n_cache;
    return true;
}

// ---------------------------------------------------------------------------
// Evaluation
// ---------------------------------------------------------------------------

template <typename T>
void ExpressionEngine::run(const std::vector<ExprColumn>& columns,
                           std::size_t n_rows, double* out, std::uint64_t* words,
                           Blocks<T>& s) const {
    const std::size_t depth = static_cast<std::size_t>(program_depth_);
    if (s.stack.size() < depth * kBlock) s.stack.assign(depth * kBlock, T(0));
    if (s.bstack.size() < depth * kBlock) s.bstack.assign(depth * kBlock, 0);
    if (s.is_bool.size() < depth) s.is_bool.assign(depth, 0);
    if (s.is_scalar.size() < depth) {
        s.is_scalar.assign(depth, 0);
        s.scalar_value.assign(depth, T(0));
    }
    const std::size_t n_cache = static_cast<std::size_t>(program_cache_size_);
    if (n_cache > 0) {
        if (s.cache.size() < n_cache * kBlock) s.cache.assign(n_cache * kBlock, T(0));
        if (s.cache_bool.size() < n_cache * kBlock) s.cache_bool.assign(n_cache * kBlock, 0);
        if (s.cache_is_bool.size() < n_cache) {
            s.cache_is_bool.assign(n_cache, 0);
            s.cache_is_scalar.assign(n_cache, 0);
            s.cache_scalar.assign(n_cache, T(0));
        }
    }
    if (words != nullptr && s.pack_scratch.size() < kBlock) s.pack_scratch.assign(kBlock, 0);

    // The tier's kernels, picked once per evaluation: one indirect call per
    // block operation, and the CPU never sees an instruction it lacks.
    const KernelTable<T> k = kernels_for<T>(current_tier());

    T* stack = s.stack.data();
    unsigned char* bstack = s.bstack.data();
    char* is_bool = s.is_bool.data();
    char* is_scalar = s.is_scalar.data();
    T* scalar_value = s.scalar_value.data();

    for (std::size_t base = 0; base < n_rows; base += kBlock) {
        const std::size_t len = std::min(kBlock, n_rows - base);
        std::fill(s.is_bool.begin(), s.is_bool.end(), 0);
        int top = 0;

        // The mirror of booleanise(): a comparison's byte mask used as a
        // number. `(x > 2) * 3` is legal and means 0 or 3, so the mask is
        // widened back before any arithmetic reads the slot.
        auto numerify = [&](int slot) {
            const std::size_t sl = static_cast<std::size_t>(slot);
            if (!is_bool[sl]) return;
            const unsigned char* src = bstack + sl * kBlock;
            T* dst = stack + sl * kBlock;
            for (std::size_t i = 0; i < len; ++i) dst[i] = src[i] ? T(1) : T(0);
            is_bool[sl] = 0;
            is_scalar[sl] = 0;
        };
        auto materialise = [&](int slot) {
            numerify(slot);
            const std::size_t sl = static_cast<std::size_t>(slot);
            if (!is_scalar[sl]) return;
            T* dst = stack + sl * kBlock;
            const T v = scalar_value[sl];
            for (std::size_t i = 0; i < len; ++i) dst[i] = v;
            is_scalar[sl] = 0;
        };
        // `and`, `or` and `not` read the byte stack, so a slot holding numbers
        // is cast to bytes first -- `(x > 2) and y` is legal and its right
        // operand is a column of numbers. Nonzero is true, as in numpy.
        auto booleanise = [&](int slot) {
            const std::size_t sl = static_cast<std::size_t>(slot);
            if (is_bool[sl]) return;
            unsigned char* dst = bstack + sl * kBlock;
            if (is_scalar[sl]) {
                std::memset(dst, scalar_value[sl] != T(0) ? 1 : 0, len);
            } else {
                const T* src = stack + sl * kBlock;
                for (std::size_t i = 0; i < len; ++i) dst[i] = (src[i] != T(0)) ? 1 : 0;
            }
            is_bool[sl] = 1;
        };

        for (const VecOp& o : program_) {
            if (o.kind == OP_CONST) {
                // A push owns the slot outright: whatever it last held -- in
                // particular a comparison's byte mask -- is gone. Leaving the
                // boolean flag set makes `a>0 and b<1 or c>2` reuse slot 1 for
                // `c` while still believing it holds `b<1`.
                is_bool[top] = 0;
                is_scalar[top] = 1;
                scalar_value[top] = static_cast<T>(o.value);
                ++top;
            } else if (o.kind == OP_VAR) {
                const ExprColumn& c = columns[static_cast<std::size_t>(o.index)];
                is_bool[top] = 0;
                if (c.is_vector) {
                    k.load(c, base, len, stack + static_cast<std::size_t>(top) * kBlock);
                    is_scalar[top] = 0;
                } else {
                    is_scalar[top] = 1;
                    scalar_value[top] = broadcast_value<T>(c);
                }
                ++top;
            } else if (o.kind == OP_SAVE) {
                // A shared subtree, finished: copied aside *with* its type, so
                // a load restores the flags a push would have set.
                const std::size_t src = static_cast<std::size_t>(top - 1);
                const std::size_t c = static_cast<std::size_t>(o.index);
                if (is_bool[src]) {
                    std::memcpy(&s.cache_bool[c * kBlock], bstack + src * kBlock, len);
                    s.cache_is_bool[c] = 1;
                    s.cache_is_scalar[c] = 0;
                } else if (is_scalar[src]) {
                    s.cache_scalar[c] = scalar_value[src];
                    s.cache_is_bool[c] = 0;
                    s.cache_is_scalar[c] = 1;
                } else {
                    std::memcpy(&s.cache[c * kBlock], stack + src * kBlock, len * sizeof(T));
                    s.cache_is_bool[c] = 0;
                    s.cache_is_scalar[c] = 0;
                }
            } else if (o.kind == OP_LOADC) {
                const std::size_t dst = static_cast<std::size_t>(top);
                const std::size_t c = static_cast<std::size_t>(o.index);
                if (s.cache_is_bool[c]) {
                    std::memcpy(bstack + dst * kBlock, &s.cache_bool[c * kBlock], len);
                    is_bool[dst] = 1;
                    is_scalar[dst] = 0;
                } else if (s.cache_is_scalar[c]) {
                    is_bool[dst] = 0;
                    is_scalar[dst] = 1;
                    scalar_value[dst] = s.cache_scalar[c];
                } else {
                    std::memcpy(stack + dst * kBlock, &s.cache[c * kBlock], len * sizeof(T));
                    is_bool[dst] = 0;
                    is_scalar[dst] = 0;
                }
                ++top;
            } else if (o.kind == OP_POWC) {
                numerify(top - 1);
                if (is_scalar[top - 1]) {
                    T& v = scalar_value[top - 1];
                    v = static_cast<T>(std::pow(static_cast<double>(v), o.value));
                    continue;
                }
                k.powc(o.value, stack + static_cast<std::size_t>(top - 1) * kBlock, len);
            } else if (o.kind == OP_BIN && o.index >= B_LT && o.index <= B_NE) {
                // comparison: two numbers in, one byte mask out
                const int rhs = --top, lhs = top - 1;
                materialise(lhs);
                materialise(rhs);
                k.cmp(o.index, stack + static_cast<std::size_t>(lhs) * kBlock,
                      stack + static_cast<std::size_t>(rhs) * kBlock,
                      bstack + static_cast<std::size_t>(lhs) * kBlock, len);
                is_bool[lhs] = 1;
            } else if (o.kind == OP_BIN && (o.index == B_AND || o.index == B_OR)) {
                const int rhs = --top, lhs = top - 1;
                booleanise(lhs);
                booleanise(rhs);
                k.bcombine(o.index, bstack + static_cast<std::size_t>(lhs) * kBlock,
                           bstack + static_cast<std::size_t>(rhs) * kBlock, len);
                is_bool[lhs] = 1;
            } else if (o.kind == OP_FUN && o.index == F_NOT) {
                booleanise(top - 1);
                k.bnot(bstack + static_cast<std::size_t>(top - 1) * kBlock, len);
                is_bool[top - 1] = 1;
            } else if (o.kind == OP_BIN) {
                const int rhs = --top, lhs = top - 1;
                numerify(lhs);
                numerify(rhs);
                const bool rs = is_scalar[rhs] != 0;
                const bool ls = is_scalar[lhs] != 0;
                if (ls && rs) {
                    // Both still scalar: fold, and no array is touched at all.
                    T& a = scalar_value[lhs];
                    const T b = scalar_value[rhs];
                    switch (o.index) {
                        case B_ADD: a += b; break;
                        case B_SUB: a -= b; break;
                        case B_MUL: a *= b; break;
                        case B_DIV: a /= b; break;
                        default: a = std::pow(a, b);
                    }
                    continue;
                }
                if (rs && o.index == B_POW) {
                    // vector ** scalar takes the same reciprocal/sqrt/square
                    // kernels a folded constant exponent does, whether the
                    // exponent was written as a literal or arrived as a column.
                    k.powc(static_cast<double>(scalar_value[rhs]),
                           stack + static_cast<std::size_t>(lhs) * kBlock, len);
                    continue;
                }
                if (rs && o.index <= B_DIV) {
                    k.bin_s(o.index, stack + static_cast<std::size_t>(lhs) * kBlock,
                            scalar_value[rhs], len);
                    continue;
                }
                if (ls && o.index <= B_DIV) {
                    k.bin_sv(o.index, stack + static_cast<std::size_t>(lhs) * kBlock,
                             stack + static_cast<std::size_t>(rhs) * kBlock,
                             scalar_value[lhs], len);
                    is_scalar[lhs] = 0;
                    continue;
                }
                materialise(lhs);
                materialise(rhs);
                k.bin(o.index, stack + static_cast<std::size_t>(lhs) * kBlock,
                      stack + static_cast<std::size_t>(rhs) * kBlock, len);
            } else if (binary_function(o.index)) {
                const int rhs = --top, lhs = top - 1;
                materialise(lhs);
                materialise(rhs);
                apply_fun2(o.index, stack + static_cast<std::size_t>(lhs) * kBlock,
                           stack + static_cast<std::size_t>(rhs) * kBlock, len);
            } else {
                numerify(top - 1);
                if (is_scalar[top - 1]) {
                    T& v = scalar_value[top - 1];
                    v = static_cast<T>(apply_scalar_fun(o.index, static_cast<double>(v)));
                    continue;
                }
                k.fun(o.index, stack + static_cast<std::size_t>(top - 1) * kBlock, len);
            }
        }

        // The block's closing store, and the only place the two callers part.
        // Truthiness is numpy's cast to bool: anything that is not zero is
        // true, which keeps a negative value and a NaN true. A gate written as
        // a comparison never reaches that rule -- its slot is already a byte
        // mask and packs straight out.
        if (words != nullptr) {
            // kBlock is a multiple of 64, so a block always starts on a word.
            std::uint64_t* w = words + (base >> 6);
            if (is_bool[0]) {
                k.pack(bstack, len, w);
            } else if (is_scalar[0]) {
                const bool t = scalar_value[0] != T(0);
                std::size_t k = 0;
                for (; k + 64 <= len; k += 64) w[k >> 6] = t ? ~0ULL : 0ULL;
                if (k < len) w[k >> 6] = t ? ((1ULL << (len - k)) - 1ULL) : 0ULL;
            } else {
                unsigned char* tmp = s.pack_scratch.data();
                const T* v = stack;
                for (std::size_t i = 0; i < len; ++i) tmp[i] = (v[i] != T(0)) ? 1 : 0;
                k.pack(tmp, len, w);
            }
        } else if (is_bool[0]) {
            const unsigned char* m = bstack;
            for (std::size_t i = 0; i < len; ++i) out[base + i] = m[i] ? 1.0 : 0.0;
        } else if (is_scalar[0]) {
            const double v = static_cast<double>(scalar_value[0]);
            for (std::size_t i = 0; i < len; ++i) out[base + i] = v;
        } else {
            const T* v = stack;
            for (std::size_t i = 0; i < len; ++i) out[base + i] = static_cast<double>(v[i]);
        }
    }
}

void ExpressionEngine::dispatch(const std::vector<ExprColumn>& columns,
                                std::size_t n_rows, double* out,
                                std::uint64_t* words) const {
    if (program_.empty()) {
        throw std::domain_error(
            "ExpressionEngine: no compiled program; compile() must succeed first");
    }
    if (columns.size() != variables_.size()) {
        throw std::domain_error(
            "ExpressionEngine: one column is needed per variable, in the order "
            "variables() lists them");
    }
    for (const ExprColumn& c : columns) {
        if (c.data == nullptr) {
            throw std::domain_error("ExpressionEngine: a column has no data");
        }
    }
    if (n_rows == 0) return;
    // Float32 columns are evaluated in float32: nothing is widened, twice as
    // many lanes fit a SIMD register, and the answer is bit-for-bit what numpy
    // gives over the same columns. Any other mix runs in double, which is exact
    // for every integer type up to 2^53.
    bool all_f32 = !columns.empty();
    for (const ExprColumn& c : columns) {
        if (c.type != ExprScalarType::Float32) { all_f32 = false; break; }
    }
    if (all_f32) {
        run<float>(columns, n_rows, out, words, scratch32_);
    } else {
        run<double>(columns, n_rows, out, words, scratch64_);
    }
}

void ExpressionEngine::compute_mask(const std::vector<ExprColumn>& columns,
                                    std::size_t n_rows, std::uint64_t* words) const {
    dispatch(columns, n_rows, nullptr, words);
}

void ExpressionEngine::compute_values(const std::vector<ExprColumn>& columns,
                                      std::size_t n_rows, double* out) const {
    dispatch(columns, n_rows, out, nullptr);
}

}  // namespace pto


namespace pto {
namespace {

struct CodecRegistry {
    std::mutex mutex;
    std::map<std::string, Codec> codecs;
    CodecRegistry() {
        for (const Codec& codec : detail::builtin_codecs())
            codecs.emplace(codec.name, codec);
    }
};

CodecRegistry& codec_registry() {
    static CodecRegistry* r = new CodecRegistry();   // never destroyed: codecs outlive static teardown
    return *r;
}

bool find_codec(const std::string& name, Codec* out) {
    CodecRegistry& r = codec_registry();
    std::lock_guard<std::mutex> lock(r.mutex);
    std::map<std::string, Codec>::const_iterator it = r.codecs.find(name);
    if (it == r.codecs.end()) return false;
    *out = it->second;
    return true;
}

}  // namespace

void register_codec(const Codec& codec) {
    if (codec.name.empty() || (!codec.compress && !codec.decompress)) return;
    CodecRegistry& r = codec_registry();
    std::lock_guard<std::mutex> lock(r.mutex);
    r.codecs[codec.name] = codec;
}

void unregister_codec(const std::string& name) {
    CodecRegistry& r = codec_registry();
    std::lock_guard<std::mutex> lock(r.mutex);
    r.codecs.erase(name);
}

bool codec_by_name(const std::string& name, Codec& out) {
    Codec c;
    if (!find_codec(name, &c)) return false;
    out = c;
    return true;
}

bool has_codec(const std::string& name) {
    Codec c;
    return find_codec(name, &c);
}

bool can_compress(const std::string& name) {
    Codec c;
    return find_codec(name, &c) && static_cast<bool>(c.compress);
}

bool can_decompress(const std::string& name) {
    Codec c;
    return find_codec(name, &c) && static_cast<bool>(c.decompress);
}

std::vector<std::string> codecs() {
    CodecRegistry& r = codec_registry();
    std::lock_guard<std::mutex> lock(r.mutex);
    std::vector<std::string> names;
    for (std::map<std::string, Codec>::const_iterator it = r.codecs.begin(); it != r.codecs.end(); ++it)
        names.push_back(it->first);
    return names;
}

bool compress_bytes(const std::string& codec, const unsigned char* in, std::size_t n,
                    int level, std::vector<unsigned char>& out) {
    Codec c;
    if (!find_codec(codec, &c) || !c.compress) { out.clear(); return false; }
    try { return c.compress(in, n, level, out); } catch (...) { out.clear(); return false; }
}

bool train_dictionary(const std::string& codec, const unsigned char* samples,
                      const std::size_t* sizes, std::size_t count, std::size_t capacity,
                      std::vector<unsigned char>& dictionary) {
    Codec c;
    if (!find_codec(codec, &c) || !c.train) return false;
    try { return c.train(samples, sizes, count, capacity, dictionary); } catch (...) { return false; }
}

bool compress_with_dictionary(const std::string& codec, const unsigned char* in, std::size_t n,
                              int level, const std::vector<unsigned char>& dictionary,
                              std::vector<unsigned char>& out) {
    Codec c;
    if (!find_codec(codec, &c) || !c.compress_with) return false;
    try { return c.compress_with(in, n, level, dictionary, out); } catch (...) { return false; }
}

namespace detail {
bool can_expand_to(const std::string& codec, std::uint64_t n, std::uint64_t raw_size) {
    CodecRegistry& r = codec_registry();
    std::lock_guard<std::mutex> lock(r.mutex);
    const auto it = r.codecs.find(codec);
    return it == r.codecs.end() || within_ratio(it->second.max_ratio, n, raw_size);
}
}  // namespace detail

bool decompress_with_dictionary(const std::string& codec, const unsigned char* in, std::size_t n,
                                std::size_t raw_size, const std::vector<unsigned char>& dictionary,
                                std::vector<unsigned char>& out) {
    if (!detail::can_expand_to(codec, n, raw_size)) { out.clear(); return false; }
    Codec c;
    if (!find_codec(codec, &c) || !c.decompress_with) return false;
    try { return c.decompress_with(in, n, raw_size, dictionary, out); } catch (...) { return false; }
}

bool decompress_bytes(const std::string& codec, const unsigned char* in, std::size_t n,
                      std::size_t raw_size, std::vector<unsigned char>& out) {
    Codec c;
    if (!find_codec(codec, &c) || !c.decompress || !detail::can_expand_to(codec, n, raw_size)) {
        out.clear();
        return false;
    }
    try {
        // Without a limit to the ratio (Brotli), a size far beyond the usual is not taken at its
        // word: 0 asks for the output to grow as the stream delivers it.
        if (c.max_ratio == 0 && raw_size > (std::size_t(64) << 20) && raw_size / 1024 > n)
            return c.decompress(in, n, 0, out) && out.size() == raw_size;
        return c.decompress(in, n, raw_size, out);
    } catch (...) { out.clear(); return false; }
}

Encoding split_encoding(const std::string& encoding) {
    Encoding e;
    const std::string::size_type plus = encoding.find('+');
    if (plus == std::string::npos || plus + 1 >= encoding.size()) {
        e.inner = encoding;
        return e;
    }
    e.inner = encoding.substr(0, plus);
    const std::string rest = encoding.substr(plus + 1);
    const std::string::size_type next = rest.find('+');
    e.codec = rest.substr(0, next);
    if (next != std::string::npos && next + 1 < rest.size()) e.extra = rest.substr(next + 1);
    return e;
}

}  // namespace pto

// ===========================================================================
// .dstore implementation
// ===========================================================================
namespace pto {


namespace {

/// 2 added a per-column description; a version 1 file reads under 2 with an
/// empty one. 3 stores that description as msgpack rather than as JSON text,
/// in the same length-prefixed slot -- \ref metadata_to_msgpack says
/// why. A version 2 file still reads: the slot is there and holds text, so
/// only the decode differs.
/// Version 4 adds a codec, a transform and a raw size to every blob record.
/// A file that uses no codec is still written as version 3, so a reader that
/// predates 4 opens everything it could open before.
const std::uint32_t kVersion = 6;        ///< the newest this reader reads
const std::uint32_t kVersionCoded = 4;   ///< what write_store writes with a codec
const std::uint32_t kVersionRaw = 3;
const std::uint32_t kFlagLittleEndian = 1u << 0;

// The codec ids the format records. The names are what the registry knows
// the codecs by; the ids never change meaning.
const std::uint8_t kCodecNone = 0;
const char* const kCodecNames[] = {"", "zstd", "brotli", "lz4", "deflate"};
const std::uint8_t kCodecCount = 5;

std::uint8_t codec_id(const std::string& name) {
    for (std::uint8_t k = 1; k < kCodecCount; k++)
        if (name == kCodecNames[k]) return k;
    return kCodecNone;
}

// A transform byte: kind in the high nibble, element width in the low one.
const std::uint8_t kTransformDelta = 0x10;
const std::uint8_t kTransformShuffle = 0x20;
/// Version 5: UInt8 values of `w` significant bits (the low nibble, 1..7)
/// packed into a little-endian bit stream, value k at bit k * w. A fixed
/// width keeps random access: any range decodes alone.
const std::uint8_t kTransformPack = 0x30;

/// Pack `n` values of `bits` bits each; false when a value does not fit.
bool bit_pack(const unsigned char* in, std::size_t n, unsigned bits,
              std::vector<unsigned char>& out) {
    out.assign((n * bits + 7) / 8 + 8, 0);   // 8 spare bytes for whole-word stores
    const unsigned limit = 1u << bits;
    std::size_t bit = 0;
    for (std::size_t i = 0; i < n; ++i, bit += bits) {
        if (in[i] >= limit) return false;
        std::uint64_t word;
        std::memcpy(&word, out.data() + bit / 8, 8);
        word |= static_cast<std::uint64_t>(in[i]) << (bit % 8);
        std::memcpy(out.data() + bit / 8, &word, 8);
    }
    out.resize((n * bits + 7) / 8);
    return true;
}

/// Version 6: UInt8 values Huffman-coded (canonical, codes of at most 12
/// bits, written LSB-first and bit-reversed so a 12-bit window indexes a
/// table). Layout: u32 n, u16 symbols, symbols x {u8 value, u8 length},
/// u32 samples, samples x u64 bit position of value 1024 k, then the bits.
/// A range decodes from the sample before it: random access at ~4.2 bits a
/// residue.
const std::uint8_t kTransformHuffman = 0x40;
const unsigned kHuffmanMaxBits = 12;
const std::size_t kHuffmanSample = 1024;

/// Canonical code lengths for `freq` (256 symbols), at most `limit` bits;
/// false when that cannot be met (then the caller stores otherwise).
bool huffman_lengths(const std::uint64_t* freq, unsigned limit, unsigned char* len) {
    std::vector<std::pair<std::uint64_t, int>> sym;
    for (int k = 0; k < 256; ++k) {
        len[k] = 0;
        if (freq[k]) sym.push_back({freq[k], k});
    }
    if (sym.empty()) return true;
    if (sym.size() == 1) { len[sym[0].second] = 1; return true; }
    // Flatten the frequencies until the tree fits the limit.
    std::vector<std::uint64_t> f(sym.size());
    for (std::size_t i = 0; i < sym.size(); ++i) f[i] = sym[i].first;
    for (int attempt = 0; attempt < 40; ++attempt) {
        // Huffman by a two-queue merge over the sorted leaves
        std::vector<std::size_t> order(f.size());
        for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
        std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return f[a] < f[b]; });
        struct Node { std::uint64_t w; int left, right; };
        std::vector<Node> nodes;
        for (std::size_t i : order) nodes.push_back({f[i], -1, static_cast<int>(i)});
        std::size_t leaf = 0, inner = order.size();
        auto take = [&]() {
            if (leaf < order.size() && (inner >= nodes.size() || nodes[leaf].w <= nodes[inner].w)) return leaf++;
            return inner++;
        };
        while (nodes.size() - inner + (order.size() - leaf) > 1) {
            const std::size_t a = take(), b = take();
            nodes.push_back({nodes[a].w + nodes[b].w, static_cast<int>(a), static_cast<int>(b)});
        }
        // depths from the root down
        std::vector<unsigned> depth(nodes.size(), 0);
        unsigned deepest = 0;
        for (std::size_t i = nodes.size(); i-- > order.size();) {
            const Node& n = nodes[i];
            depth[static_cast<std::size_t>(n.left)] = depth[i] + 1;
            depth[static_cast<std::size_t>(n.right)] = depth[i] + 1;
        }
        for (std::size_t i = 0; i < order.size(); ++i) deepest = std::max(deepest, depth[i]);
        if (deepest <= limit) {
            for (std::size_t i = 0; i < order.size(); ++i)
                len[sym[static_cast<std::size_t>(nodes[i].right)].second] = static_cast<unsigned char>(depth[i]);
            return true;
        }
        for (std::uint64_t& v : f) v = v / 2 + 1;
    }
    return false;
}

/// The canonical codes, bit-reversed for LSB-first writing.
void huffman_codes(const unsigned char* len, std::uint32_t* code) {
    unsigned count[kHuffmanMaxBits + 2] = {0};
    for (int k = 0; k < 256; ++k) if (len[k]) ++count[len[k]];
    std::uint32_t next[kHuffmanMaxBits + 2] = {0};
    std::uint32_t c = 0;
    for (unsigned b = 1; b <= kHuffmanMaxBits; ++b) {
        c = (c + count[b - 1]) << 1;
        next[b] = c;
    }
    for (int k = 0; k < 256; ++k) {
        code[k] = 0;
        if (!len[k]) continue;
        const std::uint32_t v = next[len[k]]++;
        std::uint32_t r = 0;
        for (unsigned b = 0; b < len[k]; ++b) r |= ((v >> b) & 1u) << (len[k] - 1 - b);
        code[k] = r;
    }
}

bool huffman_encode(const unsigned char* in, std::size_t n, std::vector<unsigned char>& out) {
    std::uint64_t freq[256] = {0};
    for (std::size_t i = 0; i < n; ++i) ++freq[in[i]];
    unsigned char len[256];
    if (!huffman_lengths(freq, kHuffmanMaxBits, len)) return false;
    std::uint32_t code[256];
    huffman_codes(len, code);
    std::uint16_t symbols = 0;
    for (int k = 0; k < 256; ++k) symbols += len[k] != 0;
    const std::uint32_t samples = static_cast<std::uint32_t>((n + kHuffmanSample - 1) / kHuffmanSample);
    std::uint64_t total = 0;
    for (int k = 0; k < 256; ++k) total += freq[k] * len[k];
    const std::size_t head = 4 + 2 + 2 * std::size_t(symbols) + 4 + 8 * std::size_t(samples);
    out.assign(head + static_cast<std::size_t>((total + 7) / 8) + 8, 0);
    const std::uint32_t n32 = static_cast<std::uint32_t>(n);
    std::memcpy(out.data(), &n32, 4);
    std::memcpy(out.data() + 4, &symbols, 2);
    std::size_t at = 6;
    for (int k = 0; k < 256; ++k) {
        if (!len[k]) continue;
        out[at++] = static_cast<unsigned char>(k);
        out[at++] = len[k];
    }
    std::memcpy(out.data() + at, &samples, 4);
    const std::size_t sample_at = at + 4;
    unsigned char* bits = out.data() + head;
    std::uint64_t bit = 0;
    for (std::size_t i = 0; i < n; ++i) {
        if (i % kHuffmanSample == 0) std::memcpy(out.data() + sample_at + 8 * (i / kHuffmanSample), &bit, 8);
        std::uint64_t word;
        std::memcpy(&word, bits + bit / 8, 8);
        word |= std::uint64_t(code[in[i]]) << (bit % 8);
        std::memcpy(bits + bit / 8, &word, 8);
        bit += len[in[i]];
    }
    out.resize(head + static_cast<std::size_t>((total + 7) / 8));
    return true;
}

/// Values [first, first + count) of a Huffman-coded segment of `bytes` bytes.
void huffman_decode(const unsigned char* p, std::size_t bytes, std::uint64_t first,
                    std::uint64_t count, unsigned char* out) {
    auto bad = []() { throw std::runtime_error("store file: invalid Huffman segment"); };
    if (bytes < 10) bad();
    std::uint32_t n = 0;
    std::uint16_t symbols = 0;
    std::memcpy(&n, p, 4);
    std::memcpy(&symbols, p + 4, 2);
    std::size_t at = 6 + 2 * std::size_t(symbols);
    if (at + 4 > bytes || first + count > n) bad();
    std::uint32_t samples = 0;
    std::memcpy(&samples, p + at, 4);
    const std::size_t sample_at = at + 4;
    const std::size_t head = sample_at + 8 * std::size_t(samples);
    if (head > bytes || samples != (n + kHuffmanSample - 1) / kHuffmanSample) bad();
    // the table: the next 12 bits -> {value, length}. Kept per thread for the last code seen,
    // which is matched by content: another segment can lie at the same address later.
    thread_local std::vector<std::uint16_t> table;
    thread_local std::vector<unsigned char> table_for;
    if (table.empty() || table_for.size() != at - 4 || std::memcmp(table_for.data(), p + 4, at - 4) != 0) {
        table_for.clear();
        unsigned char len[256] = {0};
        for (std::uint16_t k = 0; k < symbols; ++k) {
            const unsigned char v = p[6 + 2 * k], l = p[7 + 2 * k];
            if (l == 0 || l > kHuffmanMaxBits) bad();
            len[v] = l;
        }
        std::uint32_t code[256];
        huffman_codes(len, code);
        table.assign(std::size_t(1) << kHuffmanMaxBits, 0);
        for (int k = 0; k < 256; ++k) {
            if (!len[k]) continue;
            for (std::uint32_t fill = code[k]; fill < (1u << kHuffmanMaxBits); fill += 1u << len[k])
                table[fill] = static_cast<std::uint16_t>(k | (len[k] << 8));
        }
        table_for.assign(p + 4, p + at);
    }
    const unsigned char* bits = p + head;
    const std::size_t nbits = bytes - head;
    const std::uint64_t s = first / kHuffmanSample;
    std::uint64_t bit = 0;
    std::memcpy(&bit, p + sample_at + 8 * s, 8);
    const std::uint64_t mask = (1u << kHuffmanMaxBits) - 1;
    for (std::uint64_t i = s * kHuffmanSample; i < first + count; ++i) {
        if (bit / 8 >= nbits) bad();
        std::uint64_t word = 0;
        const std::size_t byte = static_cast<std::size_t>(bit / 8);
        std::memcpy(&word, bits + byte, std::min<std::size_t>(8, nbits - byte));
        const std::uint16_t e = table[(word >> (bit % 8)) & mask];
        const unsigned l = e >> 8;
        if (l == 0) bad();
        if (i >= first) out[i - first] = static_cast<unsigned char>(e & 0xFF);
        bit += l;
    }
}

/// Version 6: reference rows. A ragged UInt8 column may reference a ragged
/// UInt8 column of its parent level; each row is then stored as a script
/// against its parent row there: literally, or as the reference span it
/// covers plus the differences (substitutions, deletions, insertions) at
/// Rice-coded gaps, literals `w` bits each. Bits LSB-first:
///   literal: 0, gamma(n + 1), n x w bits
///   script:  1, gamma(n + 1), gamma(start + 1), gamma(span + 1), 4 bits k,
///            gamma(events + 1), events x {rice_k(gap), 2 bits kind,
///            kind 0 (substitution): w bits; 1 (deletion); 2 (insertion before
///            the column): gamma(len), len x w bits}
struct BitWriter {
    std::vector<unsigned char> b;
    std::uint64_t bit = 0;
    void put(std::uint64_t v, unsigned width) {
        for (unsigned k = 0; k < width; ++k, ++bit) {
            if (bit / 8 >= b.size()) b.push_back(0);
            if ((v >> k) & 1u) b[bit / 8] |= static_cast<unsigned char>(1u << (bit % 8));
        }
    }
    void gamma(std::uint64_t x) {   // x >= 1
        unsigned n = 0;
        while ((x >> n) > 1) ++n;
        put(0, n);
        put(1, 1);
        put(x, n);                  // the low n bits (the top one is implied)
    }
    void rice(std::uint64_t x, unsigned k) {
        for (std::uint64_t q = x >> k; q > 0; --q) put(1, 1);
        put(0, 1);
        put(x, k);
    }
};

struct BitReader {
    const unsigned char* p;
    std::size_t bytes;
    std::uint64_t bit = 0;
    unsigned one() {
        if (bit / 8 >= bytes) throw std::runtime_error("store file: a reference row is truncated");
        const unsigned v = (p[bit / 8] >> (bit % 8)) & 1u;
        ++bit;
        return v;
    }
    std::uint64_t get(unsigned width) {
        std::uint64_t v = 0;
        for (unsigned k = 0; k < width; ++k) v |= std::uint64_t(one()) << k;
        return v;
    }
    std::uint64_t gamma() {
        unsigned n = 0;
        while (one() == 0) if (++n > 63) throw std::runtime_error("store file: invalid reference row");
        return (std::uint64_t(1) << n) | get(n);
    }
    std::uint64_t rice(unsigned k) {
        std::uint64_t q = 0;
        while (one() == 1) if (++q > (std::uint64_t(1) << 40)) throw std::runtime_error("store file: invalid reference row");
        return (q << k) | get(k);
    }
};

/// How a referencing column's literals are written: `w` bits each, or a
/// canonical Huffman code (at most 12 bits, bit-reversed, LSB-first).
struct LiteralCode {
    unsigned w = 8;
    bool huffman = false;
    unsigned char len[256] = {0};
    std::uint32_t code[256] = {0};
    std::vector<std::uint16_t> table;   // next 12 bits -> value | length << 8

    void set_lengths(const unsigned char* lengths) {
        huffman = true;
        for (int k = 0; k < 256; ++k)
            if (lengths[k] > kHuffmanMaxBits) throw std::runtime_error("store file: invalid literal code");
        std::memcpy(len, lengths, 256);
        huffman_codes(len, code);
        table.assign(std::size_t(1) << kHuffmanMaxBits, 0);
        for (int k = 0; k < 256; ++k) {
            if (!len[k]) continue;
            for (std::uint32_t fill = code[k]; fill < (1u << kHuffmanMaxBits); fill += 1u << len[k])
                table[fill] = static_cast<std::uint16_t>(k | (len[k] << 8));
        }
    }
    void check(const unsigned char* v, std::size_t n) const {
        for (std::size_t i = 0; i < n; ++i) {
            if (huffman ? len[v[i]] == 0 : (w < 8 && (v[i] >> w)))
                throw std::runtime_error(huffman ? "StoreWriter: a value has no literal code"
                                                 : "StoreWriter: a value does not fit in " +
                                                           std::to_string(w) + " literal bits");
        }
    }
    void put(BitWriter& out, unsigned char v) const {
        if (huffman) out.put(code[v], len[v]);
        else out.put(v, w);
    }
    unsigned char get(BitReader& in) const {
        if (!huffman) return static_cast<unsigned char>(in.get(w));
        // peek up to 12 bits (zero past the end), then consume the code's length
        std::uint64_t window = 0;
        for (unsigned k = 0; k < kHuffmanMaxBits && (in.bit + k) / 8 < in.bytes; ++k)
            window |= std::uint64_t((in.p[(in.bit + k) / 8] >> ((in.bit + k) % 8)) & 1u) << k;
        const std::uint16_t e = table[window];
        const unsigned l = e >> 8;
        if (l == 0 || (in.bit + l + 7) / 8 > in.bytes + 1)
            throw std::runtime_error("store file: invalid reference row");
        in.bit += l;
        if (in.bit > in.bytes * 8) throw std::runtime_error("store file: a reference row is truncated");
        return static_cast<unsigned char>(e & 0xFF);
    }
};

/// Script versions: 1 (the first, literals `w` bits, the parent's row only)
/// and 2 (a reference selector -- the parent's row, or a sibling row `d`
/// earlier in the same parent -- and literals by LiteralCode).
const unsigned kMaxReferenceDepth = 8;   ///< a row resolves through at most 8 others of its column
/// The same across columns, whose references may refer on. Beyond it a file is damaged.
const unsigned kMaxReferenceChain = 64;

struct ScriptHead {
    unsigned mode = 0;            // 0 literal, 1 edited
    std::uint64_t sibling = 0;    // 0: the parent's row
};

std::vector<unsigned char> literal_script(const unsigned char* v, std::size_t n,
                                          const LiteralCode& lit) {
    lit.check(v, n);
    BitWriter out;
    out.put(0, 1);
    out.gamma(n + 1);
    for (std::size_t i = 0; i < n; ++i) lit.put(out, v[i]);
    return out.b;
}

/// The script of `v` against `ref` along `alignment` ('M', 'I', 'D' over the
/// two; leading and trailing 'D' mark the reference span); `sibling` > 0:
/// the reference is the row that many rows earlier.
std::vector<unsigned char> reference_script(const unsigned char* v, std::size_t n,
                                            const unsigned char* ref, std::size_t ref_n,
                                            const std::string& alignment, const LiteralCode& lit,
                                            std::uint64_t sibling) {
    lit.check(v, n);
    std::size_t first = 0, last = alignment.size();
    while (first < last && alignment[first] == 'D') ++first;
    while (last > first && alignment[last - 1] == 'D') --last;
    struct Event { std::uint64_t column; unsigned kind; std::size_t at, len; };
    std::vector<Event> events;
    std::size_t col = 0, vi = 0;   // column within the span, position in v
    for (std::size_t k = first; k < last; ++k) {
        const char op = alignment[k];
        if (op == 'M') {
            if (first + col >= ref_n || vi >= n) throw std::runtime_error("StoreWriter: the alignment overruns its rows");
            if (v[vi] != ref[first + col]) events.push_back({col, 0, vi, 1});
            ++col; ++vi;
        } else if (op == 'D') {
            if (first + col >= ref_n) throw std::runtime_error("StoreWriter: the alignment overruns its rows");
            events.push_back({col, 1, vi, 0});
            ++col;
        } else if (op == 'I') {
            if (vi >= n) throw std::runtime_error("StoreWriter: the alignment overruns its rows");
            if (!events.empty() && events.back().kind == 2 && events.back().column == col)
                ++events.back().len;
            else
                events.push_back({col, 2, vi, 1});
            ++vi;
        } else {
            throw std::runtime_error("StoreWriter: an alignment is made of M, I and D");
        }
    }
    if (vi != n || first + col > ref_n) throw std::runtime_error("StoreWriter: the alignment does not cover its rows");
    // An insertion must come before a substitution or deletion at its column.
    std::stable_sort(events.begin(), events.end(), [](const Event& a, const Event& b) {
        if (a.column != b.column) return a.column < b.column;
        return (a.kind == 2) > (b.kind == 2);
    });
    const std::uint64_t span = col;
    double mean = events.empty() ? 1.0 : double(span) / double(events.size());
    unsigned k = 0;
    while (k < 15 && double(std::uint64_t(1) << (k + 1)) <= mean * 0.69) ++k;
    BitWriter out;
    out.put(1, 1);
    if (sibling) { out.put(1, 1); out.gamma(sibling); }
    else out.put(0, 1);
    out.gamma(n + 1);
    out.gamma(first + 1);
    out.gamma(span + 1);
    out.put(k, 4);
    out.gamma(events.size() + 1);
    std::uint64_t previous = 0;
    for (const Event& e : events) {
        out.rice(e.column - previous, k);
        previous = e.column;
        out.put(e.kind, 2);
        if (e.kind == 0) lit.put(out, v[e.at]);
        if (e.kind == 2) {
            out.gamma(e.len);
            for (std::size_t i = 0; i < e.len; ++i) lit.put(out, v[e.at + i]);
        }
    }
    return out.b;
}

/// What a script refers to, read from its head; `in` is left after it.
ScriptHead read_script_head(BitReader& in, unsigned version) {
    ScriptHead h;
    h.mode = in.one();
    if (h.mode == 1 && version >= 2 && in.one() == 1) h.sibling = in.gamma();
    return h;
}

/// A row from its script (its head already read) and its reference row.
void apply_script(BitReader& in, const ScriptHead& head, const unsigned char* ref,
                  std::size_t ref_n, const LiteralCode& lit, std::vector<unsigned char>& out) {
    const std::uint64_t n = in.gamma() - 1;
    // A value takes a bit at least, or comes from the reference.
    if (n > std::uint64_t(in.bytes) * 8 + ref_n) throw std::runtime_error("store file: invalid reference row");
    out.clear();
    out.reserve(static_cast<std::size_t>(n));
    if (head.mode == 0) {
        for (std::uint64_t i = 0; i < n; ++i) out.push_back(lit.get(in));
        return;
    }
    const std::uint64_t first = in.gamma() - 1, span = in.gamma() - 1;
    const unsigned k = static_cast<unsigned>(in.get(4));
    const std::uint64_t n_events = in.gamma() - 1;
    if (first > ref_n || span > ref_n - first) throw std::runtime_error("store file: a reference row reaches past its reference");
    std::uint64_t column = 0, events_read = 0;
    std::uint64_t next_column = 0;
    unsigned next_kind = 3;
    auto read_event = [&]() {
        if (events_read == n_events) { next_kind = 3; next_column = span + 1; return; }
        next_column = column + in.rice(k);
        next_kind = static_cast<unsigned>(in.get(2));
        ++events_read;
    };
    read_event();
    std::uint64_t col = 0;
    while (col <= span) {
        bool consumed = false;
        while (next_kind != 3 && next_column == col) {
            column = next_column;
            if (next_kind == 2) {
                const std::uint64_t len = in.gamma();
                for (std::uint64_t i = 0; i < len; ++i) out.push_back(lit.get(in));
            } else if (next_kind == 0) {
                if (col == span) throw std::runtime_error("store file: invalid reference row");
                out.push_back(lit.get(in));
                consumed = true;
            } else if (next_kind == 1) {
                if (col == span) throw std::runtime_error("store file: invalid reference row");
                consumed = true;
            } else {
                throw std::runtime_error("store file: invalid reference row");
            }
            read_event();
            if (consumed) break;
        }
        if (col == span) break;
        if (!consumed) out.push_back(ref[first + col]);
        ++col;
    }
    if (out.size() != n || events_read != n_events || next_kind != 3)
        throw std::runtime_error("store file: invalid reference row");
}

/// Version 6: a ragged column's offsets, compact. Blocks of 64 values, each a
/// u64 base and the 63 differences to it bit-packed at the block's own width:
/// about 1.5 bytes a row instead of 8, and any value decodes from its block
/// alone. Layout: u32 n, u32 blocks, blocks x {u64 base, u64 bitpos | width << 56},
/// then the bit stream.
const std::uint8_t kTransformOffsets = 0x61;
const std::size_t kOffsetBlock = 64;

std::uint64_t read_bits(const unsigned char* p, std::size_t bytes, std::uint64_t bit,
                        unsigned width) {
    if (width == 0) return 0;
    std::uint64_t word = 0;
    const std::size_t at = static_cast<std::size_t>(bit / 8);
    std::memcpy(&word, p + at, std::min<std::size_t>(8, bytes - at));
    return (word >> (bit % 8)) & ((width >= 64) ? ~std::uint64_t(0) : ((std::uint64_t(1) << width) - 1));
}

/// Compact offsets; false when a difference needs more than 56 bits (then
/// the segment stays raw).
bool encode_offsets(const std::uint64_t* v, std::size_t n, std::vector<unsigned char>& out) {
    const std::size_t blocks = (n + kOffsetBlock - 1) / kOffsetBlock;
    std::vector<unsigned> widths(blocks, 0);
    std::uint64_t total_bits = 0;
    for (std::size_t b = 0; b < blocks; ++b) {
        const std::size_t first = b * kOffsetBlock, end = std::min(n, first + kOffsetBlock);
        std::uint64_t widest = 0;
        for (std::size_t i = first + 1; i < end; ++i) {
            if (v[i] < v[i - 1]) return false;   // not monotone: not offsets
            widest = std::max(widest, v[i] - v[i - 1]);
        }
        unsigned w = 0;
        while (w < 64 && (widest >> w) != 0) ++w;
        if (w > 56) return false;
        widths[b] = w;
        total_bits += std::uint64_t(w) * (end - first - 1);
    }
    const std::size_t head = 8 + blocks * 16;
    out.assign(head + static_cast<std::size_t>((total_bits + 7) / 8) + 8, 0);
    const std::uint32_t n32 = static_cast<std::uint32_t>(n), b32 = static_cast<std::uint32_t>(blocks);
    std::memcpy(out.data(), &n32, 4);
    std::memcpy(out.data() + 4, &b32, 4);
    unsigned char* bits = out.data() + head;
    std::uint64_t bit = 0;
    for (std::size_t b = 0; b < blocks; ++b) {
        const std::size_t first = b * kOffsetBlock, end = std::min(n, first + kOffsetBlock);
        const std::uint64_t meta = bit | (std::uint64_t(widths[b]) << 56);
        std::memcpy(out.data() + 8 + b * 16, &v[first], 8);
        std::memcpy(out.data() + 8 + b * 16 + 8, &meta, 8);
        const unsigned w = widths[b];
        for (std::size_t i = first + 1; i < end; ++i, bit += w) {
            if (w == 0) continue;
            std::uint64_t word;
            std::memcpy(&word, bits + bit / 8, 8);
            word |= (v[i] - v[i - 1]) << (bit % 8);
            std::memcpy(bits + bit / 8, &word, 8);
        }
    }
    out.resize(head + static_cast<std::size_t>((total_bits + 7) / 8));
    return true;
}

/// Values [first, first + count) of compact offsets of `bytes` bytes.
void decode_offsets(const unsigned char* p, std::size_t bytes, std::uint64_t first,
                    std::uint64_t count, std::uint64_t* out) {
    if (bytes < 8) throw std::runtime_error("store file: invalid compact offsets");
    std::uint32_t n = 0, blocks = 0;
    std::memcpy(&n, p, 4);
    std::memcpy(&blocks, p + 4, 4);
    const std::size_t head = 8 + std::size_t(blocks) * 16;
    if (head > bytes || blocks != (n + kOffsetBlock - 1) / kOffsetBlock || first + count > n)
        throw std::runtime_error("store file: invalid compact offsets");
    const unsigned char* bits = p + head;
    const std::size_t nbits = bytes - head;
    std::uint64_t i = first;
    while (i < first + count) {
        const std::size_t b = static_cast<std::size_t>(i / kOffsetBlock);
        std::uint64_t base, meta;
        std::memcpy(&base, p + 8 + b * 16, 8);
        std::memcpy(&meta, p + 8 + b * 16 + 8, 8);
        const unsigned w = static_cast<unsigned>(meta >> 56);
        const std::uint64_t at = meta & ((std::uint64_t(1) << 56) - 1);
        if (w > 56 || (w != 0 && at / 8 > nbits))
            throw std::runtime_error("store file: invalid compact offsets");
        const std::uint64_t block_first = std::uint64_t(b) * kOffsetBlock;
        const std::uint64_t block_end = std::min<std::uint64_t>(n, block_first + kOffsetBlock);
        std::uint64_t value = base;
        for (std::uint64_t j = block_first; j < block_end && j < first + count; ++j) {
            if (j > block_first) {
                const std::uint64_t bit = at + (j - block_first - 1) * w;
                if (w != 0 && (bit + w + 7) / 8 > nbits)
                    throw std::runtime_error("store file: invalid compact offsets");
                value += read_bits(bits, nbits, bit, w);
            }
            if (j >= i) out[j - first] = value;
        }
        i = block_end;
    }
}

/// Values [first, first + n) of a packed stream of `stored` bytes.
void bit_unpack(const unsigned char* packed, std::size_t stored, unsigned bits,
                std::uint64_t first, std::uint64_t n, unsigned char* out,
                unsigned start_bit = 0) {
    const std::uint64_t mask = (std::uint64_t(1) << bits) - 1;
    std::uint64_t bit = first * bits + start_bit;
    std::uint64_t i = 0;
    // whole-word loads while 8 bytes remain, then byte by byte at the end
    for (; i < n && bit / 8 + 8 <= stored; ++i, bit += bits) {
        std::uint64_t word;
        std::memcpy(&word, packed + bit / 8, 8);
        out[i] = static_cast<unsigned char>((word >> (bit % 8)) & mask);
    }
    for (; i < n; ++i, bit += bits) {
        std::uint64_t word = 0;
        const std::size_t at = static_cast<std::size_t>(bit / 8);
        std::memcpy(&word, packed + at, std::min<std::size_t>(8, stored - at));
        out[i] = static_cast<unsigned char>((word >> (bit % 8)) & mask);
    }
}

/// Delta-code `n` bytes of `width`-byte little-endian integers in place:
/// each becomes the difference to the one before, wrapping. Exact and
/// reversible whatever the values, and small where the column is sorted.
/// One loop per width, so the compiler sees a fixed element and vectorises
/// the prefix sum rather than calling memcpy with a runtime length per value.
template <typename U>
void delta_encode_t(unsigned char* b, std::size_t n) {
    const std::size_t count = n / sizeof(U);
    U prev = 0;
    for (std::size_t i = 0; i < count; i++) {
        U v;
        std::memcpy(&v, b + i * sizeof(U), sizeof(U));
        const U d = static_cast<U>(v - prev);
        prev = v;
        std::memcpy(b + i * sizeof(U), &d, sizeof(U));
    }
}
template <typename U>
void delta_decode_t(unsigned char* b, std::size_t n) {
    const std::size_t count = n / sizeof(U);
    U acc = 0;
    for (std::size_t i = 0; i < count; i++) {
        U d;
        std::memcpy(&d, b + i * sizeof(U), sizeof(U));
        acc = static_cast<U>(acc + d);
        std::memcpy(b + i * sizeof(U), &acc, sizeof(U));
    }
}
void delta_encode(unsigned char* b, std::size_t n, std::size_t width) {
    if (n < 2 * width) return;
    switch (width) {
        case 2: delta_encode_t<std::uint16_t>(b, n); break;
        case 4: delta_encode_t<std::uint32_t>(b, n); break;
        case 8: delta_encode_t<std::uint64_t>(b, n); break;
        default: break;
    }
}
void delta_decode(unsigned char* b, std::size_t n, std::size_t width) {
    if (n < 2 * width) return;
    switch (width) {
        case 2: delta_decode_t<std::uint16_t>(b, n); break;
        case 4: delta_decode_t<std::uint32_t>(b, n); break;
        case 8: delta_decode_t<std::uint64_t>(b, n); break;
        default: break;
    }
}
bool host_is_little_endian() {
    const std::uint32_t one = 1;
    unsigned char first;
    std::memcpy(&first, &one, 1);
    return first == 1;
}

/// Byte shuffle: all first bytes, then all second bytes, ... so a float
/// column's sign-and-exponent bytes sit together and compress as one run.
/// The plain loops do the elements from `i0` on.
template <std::size_t W>
void shuffle_t(const unsigned char* __restrict in, unsigned char* __restrict out, std::size_t count,
               std::size_t i0 = 0) {
    for (std::size_t k = 0; k < W; k++)
        for (std::size_t i = i0; i < count; i++) out[k * count + i] = in[i * W + k];
}
template <std::size_t W>
void unshuffle_t(const unsigned char* __restrict in, unsigned char* __restrict out, std::size_t count,
                 std::size_t i0 = 0) {
    for (std::size_t k = 0; k < W; k++)
        for (std::size_t i = i0; i < count; i++) out[i * W + k] = in[k * count + i];
}
// The floats go eight elements at a time, as a transpose of the bytes in 64-bit
// words. No intrinsics, so it is the same code on every CPU and compiler: up to
// six times the loops above with GCC on x86-64, three to four with clang on
// arm64 and x86-64. Little-endian only.
inline std::uint64_t load_word(const unsigned char* p) {
    std::uint64_t v;
    std::memcpy(&v, p, 8);
    return v;
}
inline void store_word(unsigned char* p, std::uint64_t v) { std::memcpy(p, &v, 8); }
/// Exchange the bits of `a` at `mask << shift` with those of `b` at `mask`.
inline void swap_bits(std::uint64_t& a, std::uint64_t& b, unsigned shift, std::uint64_t mask) {
    const std::uint64_t t = ((a >> shift) ^ b) & mask;
    b ^= t;
    a ^= t << shift;
}
/// Transpose the two 4 x 4 byte squares in the low and the high halves of `x`.
inline void transpose_halves(std::uint64_t (&x)[4]) {
    swap_bits(x[0], x[1], 8, 0x00FF00FF00FF00FFULL);
    swap_bits(x[2], x[3], 8, 0x00FF00FF00FF00FFULL);
    swap_bits(x[0], x[2], 16, 0x0000FFFF0000FFFFULL);
    swap_bits(x[1], x[3], 16, 0x0000FFFF0000FFFFULL);
}
/// Transpose the 8 x 8 byte square of `lo` and `hi`.
inline void transpose_square(std::uint64_t (&lo)[4], std::uint64_t (&hi)[4]) {
    transpose_halves(lo);
    transpose_halves(hi);
    for (int k = 0; k < 4; k++) swap_bits(lo[k], hi[k], 32, 0x00000000FFFFFFFFULL);
}
void shuffle_8(const unsigned char* __restrict in, unsigned char* __restrict out, std::size_t count) {
    std::size_t i = 0;
    for (; i + 8 <= count; i += 8) {
        std::uint64_t lo[4], hi[4];
        for (std::size_t k = 0; k < 4; k++) {
            lo[k] = load_word(in + (i + k) * 8);
            hi[k] = load_word(in + (i + k + 4) * 8);
        }
        transpose_square(lo, hi);
        for (std::size_t k = 0; k < 4; k++) {
            store_word(out + k * count + i, lo[k]);
            store_word(out + (k + 4) * count + i, hi[k]);
        }
    }
    shuffle_t<8>(in, out, count, i);
}
void unshuffle_8(const unsigned char* __restrict in, unsigned char* __restrict out, std::size_t count) {
    std::size_t i = 0;
    for (; i + 8 <= count; i += 8) {
        std::uint64_t lo[4], hi[4];
        for (std::size_t k = 0; k < 4; k++) {
            lo[k] = load_word(in + k * count + i);
            hi[k] = load_word(in + (k + 4) * count + i);
        }
        transpose_square(lo, hi);
        for (std::size_t k = 0; k < 4; k++) {
            store_word(out + (i + k) * 8, lo[k]);
            store_word(out + (i + k + 4) * 8, hi[k]);
        }
    }
    unshuffle_t<8>(in, out, count, i);
}
void shuffle_4(const unsigned char* __restrict in, unsigned char* __restrict out, std::size_t count) {
    std::size_t i = 0;
    for (; i + 8 <= count; i += 8) {
        std::uint64_t x[4];
        for (std::size_t k = 0; k < 4; k++) {
            std::uint32_t a, b;
            std::memcpy(&a, in + (i + k) * 4, 4);
            std::memcpy(&b, in + (i + k + 4) * 4, 4);
            x[k] = a | (static_cast<std::uint64_t>(b) << 32);
        }
        transpose_halves(x);
        for (std::size_t k = 0; k < 4; k++) store_word(out + k * count + i, x[k]);
    }
    shuffle_t<4>(in, out, count, i);
}
void unshuffle_4(const unsigned char* __restrict in, unsigned char* __restrict out, std::size_t count) {
    std::size_t i = 0;
    for (; i + 8 <= count; i += 8) {
        std::uint64_t x[4];
        for (std::size_t k = 0; k < 4; k++) x[k] = load_word(in + k * count + i);
        transpose_halves(x);
        for (std::size_t k = 0; k < 4; k++) {
            const std::uint32_t a = static_cast<std::uint32_t>(x[k]);
            const std::uint32_t b = static_cast<std::uint32_t>(x[k] >> 32);
            std::memcpy(out + (i + k) * 4, &a, 4);
            std::memcpy(out + (i + k + 4) * 4, &b, 4);
        }
    }
    unshuffle_t<4>(in, out, count, i);
}
void shuffle(const unsigned char* in, unsigned char* out, std::size_t n, std::size_t width) {
    const std::size_t count = n / width;
    switch (width) {
        case 2: shuffle_t<2>(in, out, count); break;
        case 4: host_is_little_endian() ? shuffle_4(in, out, count) : shuffle_t<4>(in, out, count); break;
        case 8: host_is_little_endian() ? shuffle_8(in, out, count) : shuffle_t<8>(in, out, count); break;
        default: std::memcpy(out, in, count * width); break;
    }
    std::memcpy(out + count * width, in + count * width, n - count * width);
}
void unshuffle(const unsigned char* in, unsigned char* out, std::size_t n, std::size_t width) {
    const std::size_t count = n / width;
    switch (width) {
        case 2: unshuffle_t<2>(in, out, count); break;
        case 4: host_is_little_endian() ? unshuffle_4(in, out, count) : unshuffle_t<4>(in, out, count); break;
        case 8: host_is_little_endian() ? unshuffle_8(in, out, count) : unshuffle_t<8>(in, out, count); break;
        default: std::memcpy(out, in, count * width); break;
    }
    std::memcpy(out + count * width, in + count * width, n - count * width);
}
const std::size_t kMagicBytes = 8;
const std::size_t kHeaderBytes = 48;

/// FNV-1a over the directory. Not a cryptographic claim -- it is there to catch
/// a file that was cut short or scribbled on, which is what actually happens.
std::uint32_t fnv1a(const unsigned char* p, std::size_t n) {
    std::uint32_t h = 2166136261u;
    for (std::size_t i = 0; i < n; i++) { h ^= p[i]; h *= 16777619u; }
    return h;
}

/*!
 * \brief A stdio file, closed when it goes out of scope.
 *
 * std::FILE rather than a fstream, and the difference is not stylistic:
 * measured on this platform's libc++, ofstream::write moves 21 MB in 0.10 s
 * where fwrite does it in 0.007 s -- thirteen times slower, and enough on its
 * own to make this format lose to HDF5 at the one thing it exists to win.
 */
class StoreHandle {
public:
    // open_file, not fopen: the narrow CRT on Windows takes the active code
    // page, so a store -- or a .pto with one embedded in it -- under a path
    // outside that page could be written and then not read back.
    StoreHandle() = default;
    StoreHandle(const char* path, const char* mode, bool report = true)
            : f_(open_file(path, mode, report)) {}
    ~StoreHandle() { close(); }
    StoreHandle(const StoreHandle&) = delete;
    StoreHandle& operator=(const StoreHandle&) = delete;

    bool ok() const { return f_ != nullptr; }
    std::FILE* get() const { return f_; }
    bool close() {
        if (f_ == nullptr) return true;
        const bool fine = std::fclose(f_) == 0;
        f_ = nullptr;
        return fine;
    }
private:
    std::FILE* f_ = nullptr;
};

/// Where a run of bytes sits in the file. Eight-byte aligned, always, so a
/// future reader can map the file and point a column straight at it.
struct BlobSegment {
    std::uint64_t offset = 0;
    std::uint64_t bytes = 0;        ///< as stored
    std::uint8_t codec = 0;         ///< kCodecNone, or a codec id
    std::uint8_t transform = 0;     ///< 0, or a transform byte
    std::uint64_t raw_bytes = 0;    ///< after decoding; equals `bytes` when raw
};

/*!
 * A blob: one run of bytes, or -- version 5 -- a list of segments, each coded
 * on its own. A segment is the unit of compression and of mapping: a raw one
 * can be pointed at, a coded one decodes without touching its neighbours, and
 * a writer streams a column as it goes, interleaved with other columns.
 * The single-run fields describe the first segment (and the whole blob when
 * there is one); `bytes` and `raw_bytes` are totals.
 */
struct BlobRef {
    std::uint64_t offset = 0;
    std::uint64_t bytes = 0;        ///< as stored
    std::uint8_t codec = 0;         ///< kCodecNone, or a codec id
    std::uint8_t transform = 0;     ///< 0, or a transform byte
    std::uint64_t raw_bytes = 0;    ///< after decoding; equals `bytes` when raw
    std::vector<BlobSegment> parts; ///< version 5, when more than one; else empty
    std::vector<std::uint64_t> starts;  ///< decoded byte offset of each part
    const std::vector<unsigned char>* dictionary = nullptr;   ///< its column's, when it has one

    /// Throws where a length cannot be: everything is sized from these before a byte is decoded.
    static void check(std::uint64_t bytes, std::uint8_t codec, std::uint8_t transform,
                      std::uint64_t raw_bytes);

    std::size_t n_parts() const { return parts.empty() ? 1 : parts.size(); }
    BlobSegment part(std::size_t k) const {
        if (!parts.empty()) return parts[k];
        BlobSegment s;
        s.offset = offset; s.bytes = bytes; s.codec = codec;
        s.transform = transform; s.raw_bytes = raw_bytes;
        return s;
    }
    std::uint64_t part_start(std::size_t k) const { return parts.empty() ? 0 : starts[k]; }
    /// The part holding decoded byte `at` (the last part for `at == raw_bytes`).
    std::size_t part_of(std::uint64_t at) const {
        if (parts.empty()) return 0;
        std::size_t lo = 0, hi = parts.size();
        while (hi - lo > 1) {
            const std::size_t mid = (lo + hi) / 2;
            if (starts[mid] <= at) lo = mid; else hi = mid;
        }
        return lo;
    }
    void add_part(const BlobSegment& s) {
        check(s.bytes, s.codec, s.transform, s.raw_bytes);
        if (s.bytes > ~std::uint64_t(0) - bytes || s.raw_bytes > ~std::uint64_t(0) - raw_bytes)
            throw std::runtime_error("store file: the lengths of a column's segments are damaged");
        if (parts.empty() && bytes == 0 && raw_bytes == 0 && offset == 0) {
            offset = s.offset; codec = s.codec; transform = s.transform;
        }
        starts.push_back(raw_bytes);
        parts.push_back(s);
        bytes += s.bytes;
        raw_bytes += s.raw_bytes;
    }
};

void BlobRef::check(std::uint64_t bytes, std::uint8_t codec, std::uint8_t transform,
                    std::uint64_t raw_bytes) {
    bool possible = true;
    if (codec != kCodecNone) {
        // An unknown codec is refused when its column is read.
        possible = codec >= kCodecCount || detail::can_expand_to(kCodecNames[codec], bytes, raw_bytes);
    } else if (transform == kTransformHuffman) {
        possible = raw_bytes / 8 <= bytes;                      // a bit a value
    } else if (transform == kTransformOffsets) {
        possible = raw_bytes / 32 <= bytes;                     // 16 bytes a block of 64
    } else if ((transform & 0xF0) == kTransformPack) {
        possible = raw_bytes / 8 <= bytes;
    } else {
        possible = raw_bytes == bytes;
    }
    if (!possible) throw std::runtime_error("store file: a column's length is damaged");
}

// --- the directory, as bytes -------------------------------------------------

struct Writer {
    std::vector<unsigned char> b;
    std::uint32_t version = kVersion;

    void raw(const void* p, std::size_t n) {
        const unsigned char* c = static_cast<const unsigned char*>(p);
        b.insert(b.end(), c, c + n);
    }
    void u8(std::uint8_t v) { raw(&v, 1); }
    void u32(std::uint32_t v) { raw(&v, 4); }
    void u64(std::uint64_t v) { raw(&v, 8); }
    void str(const std::string& s) {
        u32(static_cast<std::uint32_t>(s.size()));
        if (!s.empty()) raw(s.data(), s.size());
    }
    void segment(const BlobSegment& s) {
        u64(s.offset); u64(s.bytes); u8(s.codec); u8(s.transform); u64(s.raw_bytes);
    }
    void blob(const BlobRef& r) {
        if (version >= 5) {
            // A count, then every segment in full. An empty blob is zero parts.
            const std::size_t n = (r.parts.empty() && r.bytes == 0 && r.raw_bytes == 0) ? 0 : r.n_parts();
            u32(static_cast<std::uint32_t>(n));
            for (std::size_t k = 0; k < n; ++k) segment(r.part(k));
            return;
        }
        u64(r.offset); u64(r.bytes);
        if (version >= 4) { u8(r.codec); u8(r.transform); u64(r.raw_bytes); }
    }
};

/// Reads what Writer wrote, and refuses to run off the end. A truncated
/// directory is a corrupt file, not a reason to read whatever follows.
struct Reader {
    const unsigned char* p = nullptr;
    std::size_t n = 0, i = 0;
    /// Format version of the file this directory came from. The directory is
    /// positional, so a field added in a later version has to be consumed
    /// exactly when it is present -- including for a column being skipped.
    std::uint32_t version = kVersion;
    unsigned depth = 0;           ///< groups entered; \see GroupLevel

    void need(std::uint64_t k) const {
        if (i > n || k > n - i) throw std::runtime_error("store file: the directory is truncated");
    }
    void raw(void* out, std::size_t k) { need(k); std::memcpy(out, p + i, k); i += k; }
    std::uint8_t u8() { std::uint8_t v; raw(&v, 1); return v; }
    std::uint32_t u32() { std::uint32_t v; raw(&v, 4); return v; }
    std::uint64_t u64() { std::uint64_t v; raw(&v, 8); return v; }
    std::string str() {
        const std::uint32_t k = u32();
        need(k);
        std::string s(reinterpret_cast<const char*>(p + i), k);
        i += k;
        return s;
    }
    BlobRef blob() {
        BlobRef r;
        if (version >= 5) {
            const std::uint32_t n = u32();
            // Each record is 26 bytes; a count the directory cannot hold is a
            // corrupt file, not an allocation to attempt.
            need(std::uint64_t(n) * 26);
            for (std::uint32_t k = 0; k < n; ++k) {
                BlobSegment s;
                s.offset = u64(); s.bytes = u64(); s.codec = u8(); s.transform = u8();
                s.raw_bytes = u64();
                r.add_part(s);
            }
            if (n == 1) { r.parts.clear(); r.starts.clear(); }   // the single-run form
            return r;
        }
        r.offset = u64(); r.bytes = u64();
        if (version >= 4) { r.codec = u8(); r.transform = u8(); r.raw_bytes = u64(); }
        else r.raw_bytes = r.bytes;
        BlobRef::check(r.bytes, r.codec, r.transform, r.raw_bytes);
        return r;
    }
};

/// Groups nest at most this deep. The walks over the directory are recursive, so a damaged
/// file must not decide how deep they go.
const unsigned kMaxGroupDepth = 256;

/// One group deeper, for as long as it lives.
struct GroupLevel {
    Reader& dir;
    explicit GroupLevel(Reader& d) : dir(d) {
        if (dir.depth >= kMaxGroupDepth) throw std::runtime_error("store file: groups nest too deep");
        ++dir.depth;
    }
    ~GroupLevel() { --dir.depth; }
    GroupLevel(const GroupLevel&) = delete;
    GroupLevel& operator=(const GroupLevel&) = delete;
};

/// Version 6: the column record ends with a list of extensions,
/// `u32 n, n x {u32 tag, u32 flags, u64 length, bytes}`. A reader skips a tag it
/// does not know when its flags say it may (bit 0), else refuses the column.
const std::uint8_t kColumnExtended = 1u << 3;
const std::uint32_t kExtensionIgnorable = 1u;
const std::uint32_t kExtensionZoneMap = 1;   ///< per segment {f64 min, f64 max}
const std::uint32_t kExtensionReference = 2; ///< u8 literal bits, then the referenced column's path
const std::uint32_t kExtensionDictionary = 3; ///< the codec dictionary its segments were coded with

struct ColumnExtension {
    std::uint32_t tag = 0, flags = 0;
    std::string bytes;
};

std::vector<ColumnExtension> read_extensions(Reader& dir, std::uint8_t column_flags) {
    std::vector<ColumnExtension> out;
    if (!(column_flags & kColumnExtended)) return out;
    const std::uint32_t n = dir.u32();
    for (std::uint32_t k = 0; k < n; ++k) {
        ColumnExtension e;
        e.tag = dir.u32();
        e.flags = dir.u32();
        const std::uint64_t len = dir.u64();
        dir.need(len);
        e.bytes.assign(reinterpret_cast<const char*>(dir.p + dir.i), static_cast<std::size_t>(len));
        dir.i += static_cast<std::size_t>(len);
        out.push_back(e);
    }
    return out;
}

std::vector<std::uint64_t> read_row_starts(Reader& dir) {
    const std::uint32_t n = dir.u32();
    dir.need(std::uint64_t(n) * 8);
    std::vector<std::uint64_t> out(n);
    for (std::uint32_t k = 0; k < n; ++k) out[k] = dir.u64();
    return out;
}

// --- writing -----------------------------------------------------------------

/// Streams blobs forward, recording where each landed. Only the 48-byte header
/// is written twice: once as a placeholder, once with the real offsets.
struct BlobStream {
    std::FILE* h = nullptr;
    /// Where in the file this store begins. Every offset the directory records
    /// is relative to it, so a store written into the middle of a container is
    /// still a self-contained store.
    std::uint64_t base = 0;
    std::uint64_t pos = 0;
    bool ok = true;

    BlobStream(std::FILE* file, std::uint64_t base_) : h(file), base(base_) {
        ok = h != nullptr;
    }

    void bytes(const void* data, std::size_t n) {
        if (!ok || n == 0) return;
        if (std::fwrite(data, 1, n, h) != n) ok = false;
        pos += n;
    }
    void pad_to_8() {
        static const char zeros[8] = {0};
        const std::size_t slack = static_cast<std::size_t>(pos % 8);
        if (slack) bytes(zeros, 8 - slack);
    }
    BlobRef blob(const void* data, std::size_t n) {
        pad_to_8();
        BlobRef r;
        r.offset = pos;
        r.bytes = n;
        r.raw_bytes = n;
        bytes(data, n);
        return r;
    }
    /*!
     * A blob transformed and compressed, or raw when that is smaller or the
     * blob is below the threshold. `width` is the element width the transform
     * works in, 0 for none. Never fails into a wrong file: a codec that
     * declines leaves the blob raw, and the record says so.
     */
    BlobRef coded_blob(const void* data, std::size_t n, std::uint8_t codec, int level,
                       std::uint8_t transform, std::size_t width, std::size_t min_bytes) {
        if (codec == kCodecNone || n < min_bytes) return blob(data, n);
        const unsigned char* src = static_cast<const unsigned char*>(data);
        std::vector<unsigned char> staged;
        std::uint8_t applied = 0;
        if (transform != 0 && (width == 2 || width == 4 || width == 8) && n % width == 0) {
            staged.assign(src, src + n);
            if (transform == kTransformDelta) {
                delta_encode(staged.data(), n, width);
            } else {
                std::vector<unsigned char> tmp(n);
                shuffle(staged.data(), tmp.data(), n, width);
                staged.swap(tmp);
            }
            applied = static_cast<std::uint8_t>(transform | width);
            src = staged.data();
        }
        std::vector<unsigned char> packed;
        if (!compress_bytes(kCodecNames[codec], src, n, level, packed) || packed.size() >= n)
            return blob(data, n);
        pad_to_8();
        BlobRef r;
        r.offset = pos;
        r.bytes = packed.size();
        r.codec = codec;
        r.transform = applied;
        r.raw_bytes = n;
        bytes(packed.data(), packed.size());
        return r;
    }
};

/// What write_node compresses with, resolved once from the options.
struct CodecPlan {
    std::uint8_t codec = kCodecNone;
    int level = -1;
    bool transform = true;
    std::size_t min_bytes = 4096;
    /// The codec for one column: its own `codec` attribute wins.
    std::uint8_t for_column(const Column& c) const {
        const std::string own = c.attribute("codec");
        if (own.empty()) return codec;
        if (own == "none" || own == "raw") return kCodecNone;
        return codec_id(own);
    }

    bool uses_codec(const DataStore& store) const {
        if (codec != kCodecNone) return true;
        for (int i = 0; i < store.n_columns(); ++i)
            if (for_column(store.column(i)) != kCodecNone) return true;
        for (const std::string& name : store.group_names())
            if (uses_codec(store.group(name))) return true;
        return false;
    }
};

/// Which transform suits a column type: delta for the integers wide enough to
/// carry a difference, shuffle for the floats, nothing for bytes and codes.
std::uint8_t transform_for(ColumnType t, std::size_t* width) {
    switch (t) {
        case ColumnType::Float64: *width = 8; return kTransformShuffle;
        case ColumnType::Float32: *width = 4; return kTransformShuffle;
        case ColumnType::Int64: case ColumnType::UInt64: *width = 8; return kTransformDelta;
        case ColumnType::Int32: case ColumnType::UInt32: *width = 4; return kTransformDelta;
        case ColumnType::Int16: case ColumnType::UInt16: *width = 2; return kTransformDelta;
        default: *width = 0; return 0;
    }
}

/// Element width of a column type, or 0 for the two that are not a plain array.
std::size_t element_bytes(ColumnType t) {
    switch (t) {
        case ColumnType::Float64: return 8;
        case ColumnType::Float32: return 4;
        case ColumnType::Int64:   return 8;
        case ColumnType::Int32:   return 4;
        case ColumnType::Int16:   return 2;
        case ColumnType::Int8:    return 1;
        case ColumnType::UInt64:  return 8;
        case ColumnType::UInt32:  return 4;
        case ColumnType::UInt16:  return 2;
        case ColumnType::UInt8:   return 1;
        case ColumnType::String:  return 4;   // the codes
        case ColumnType::Bool:    return 0;   // bit-packed
    }
    return 0;
}

const std::uint8_t kColumnHasMask = 1u << 0;
/// Version 5: the column is variable-length -- `data` holds the values of
/// every row back to back, and an extra blob holds `n + 1` u64 offsets into
/// them, in values. Only StoreReader reads one; a DataStore steps over it.
const std::uint8_t kColumnRagged = 1u << 1;
/// Version 6: a ragged column that holds only its offsets -- a level's
/// extent. Row i of the parent level owns rows [o[i], o[i+1]) of the child
/// level (the group of the same name); there are no values.
const std::uint8_t kColumnExtent = 1u << 2;
struct ZoneBounds { double lo, hi; };
static_assert(sizeof(ZoneBounds) == 16, "a zone map entry is two doubles");

/// min and max of `n` values of `type`, as doubles; false for an empty run.
bool value_bounds(ColumnType type, const unsigned char* p, std::size_t n, ZoneBounds* out) {
    if (n == 0) return false;
    double lo = 0, hi = 0;
    auto run = [&](auto tag) {
        using T = decltype(tag);
        T a, b;
        std::memcpy(&a, p, sizeof(T));
        b = a;
        for (std::size_t k = 1; k < n; ++k) {
            T v;
            std::memcpy(&v, p + k * sizeof(T), sizeof(T));
            if (v < a) a = v;
            if (v > b) b = v;
        }
        lo = static_cast<double>(a);
        hi = static_cast<double>(b);
    };
    switch (type) {
        case ColumnType::Float64: run(double()); break;
        case ColumnType::Float32: run(float()); break;
        case ColumnType::Int64: run(std::int64_t()); break;
        case ColumnType::Int32: run(std::int32_t()); break;
        case ColumnType::Int16: run(std::int16_t()); break;
        case ColumnType::Int8: run(std::int8_t()); break;
        case ColumnType::UInt64: run(std::uint64_t()); break;
        case ColumnType::UInt32: run(std::uint32_t()); break;
        case ColumnType::UInt16: run(std::uint16_t()); break;
        case ColumnType::UInt8: run(std::uint8_t()); break;
        default: return false;
    }
    out->lo = lo;
    out->hi = hi;
    return true;
}

/// A ragged column's directory record ends with the first row of each values
/// segment (a count, then u64s), so a reader maps segments to rows without
/// touching the offsets.
std::vector<std::uint64_t> read_row_starts(struct Reader& dir);
struct ColumnExtension;
std::vector<ColumnExtension> read_extensions(struct Reader& dir, std::uint8_t column_flags);

/*!
 * \brief Is this byte a column type this build knows?
 *
 * A switch rather than a range check, so reordering the enum cannot quietly
 * turn one type into another here, and so adding an enumerator is a compiler
 * warning rather than a file that reads back as the wrong dtype.
 */
bool known_column_type(std::uint8_t raw) {
    switch (static_cast<ColumnType>(raw)) {
        case ColumnType::Float64:
        case ColumnType::Float32:
        case ColumnType::Int64:
        case ColumnType::Int32:
        case ColumnType::Int16:
        case ColumnType::Int8:
        case ColumnType::UInt64:
        case ColumnType::UInt32:
        case ColumnType::UInt16:
        case ColumnType::UInt8:
        case ColumnType::Bool:
        case ColumnType::String:
            return true;
    }
    return false;
}

// The numeric value of a ColumnType is written into the file, so it is part of
// the format. Appending a new type is fine; renumbering the existing ones would
// silently change the dtype of every column in every file already written.
static_assert(static_cast<int>(ColumnType::Float64) == 0 &&
              static_cast<int>(ColumnType::Bool) == 10 &&
              static_cast<int>(ColumnType::String) == 11,
              "ColumnType values are part of the .dstore format; see kVersion");

void write_node(BlobStream& out, Writer& dir, const DataStore& store,
                const CodecPlan& plan, unsigned depth = 1) {
    if (depth > kMaxGroupDepth) {      // what no reader would open is not written
        out.ok = false;
        return;
    }
    dir.str(store.label());
    dir.u64(store.n_rows());

    // The selection travels as data. This format's contract is that a store
    // comes back as it went in, so unlike the HDF5 writer it does not export a
    // gated subset -- it saves the gate.
    const BitMask& rows = store.row_mask();
    dir.u64(rows.size());
    dir.blob(out.coded_blob(rows.words(), rows.nbytes(), plan.codec, plan.level, 0, 0, plan.min_bytes));

    dir.u32(static_cast<std::uint32_t>(store.n_columns()));
    for (int c = 0; c < store.n_columns(); c++) {
        const Column& column = store.column(c);
        dir.str(column.name());
        dir.u8(static_cast<std::uint8_t>(column.type()));
        dir.u64(column.size());
        dir.u8(column.has_mask() ? kColumnHasMask : 0);
        const std::uint8_t codec = plan.for_column(column);

        if (column.type() == ColumnType::Bool) {
            dir.blob(out.coded_blob(column.bits().words(), column.bits().nbytes(),
                                    codec, plan.level, 0, 0, plan.min_bytes));
        } else {
            const std::size_t width = element_bytes(column.type());
            const void* data = column.type() == ColumnType::String
                    ? static_cast<const void*>(column.codes().data())
                    : column.data_ptr();
            std::size_t twidth = 0;
            const std::uint8_t transform = plan.transform ? transform_for(column.type(), &twidth) : 0;
            dir.blob(out.coded_blob(data, data == nullptr ? 0 : column.size() * width,
                                    codec, plan.level, transform, twidth, plan.min_bytes));
        }

        const BitMask& mask = column.mask();
        dir.u64(mask.size());
        dir.blob(out.coded_blob(mask.words(), mask.nbytes(), codec, plan.level, 0, 0, plan.min_bytes));

        // The column's description, as msgpack. The name is written above as a
        // field of its own as well, even though it is an attribute of this: a
        // subset read decides whether to skip a column before it has any reason
        // to decode, and store_columns() promises the names without reading
        // data.
        const std::vector<unsigned char> meta =
            metadata_to_msgpack(column.metadata());
        dir.u32(static_cast<std::uint32_t>(meta.size()));
        if (!meta.empty()) dir.raw(meta.data(), meta.size());

        // The dictionary of a text column, as its own little block: a count and
        // then each string with its length. Written through the same blob path
        // so it is aligned and addressable like everything else.
        if (column.type() == ColumnType::String) {
            Writer d;
            d.u32(static_cast<std::uint32_t>(column.dictionary().size()));
            for (const std::string& s : column.dictionary()) d.str(s);
            dir.blob(out.coded_blob(d.b.data(), d.b.size(), codec, plan.level, 0, 0, plan.min_bytes));
        }
    }

    const std::vector<std::string> names = store.group_names();
    dir.u32(static_cast<std::uint32_t>(names.size()));
    for (const std::string& name : names) {
        dir.str(name);
        write_node(out, dir, store.group(name), plan, depth + 1);
    }
}

// --- reading -----------------------------------------------------------------

/// Every byte the store reader has moved. \see store_bytes_read.
std::atomic<std::uint64_t> g_bytes_read{0};

struct Blobs {
    std::FILE* f = nullptr;
    std::uint64_t file_bytes = 0;
    std::uint64_t base = 0;
    /// The store's bytes when it is in memory rather than in `f`.
    const unsigned char* mem = nullptr;

    /// Throws unless every segment lies inside the store: a stored length is bounded by the file
    /// before anything is sized from it.
    const BlobRef& inside(const BlobRef& r) const {
        for (std::size_t k = 0; k < r.n_parts(); ++k) {
            const BlobSegment s = r.part(k);
            if (s.bytes != 0 && (s.offset > file_bytes || s.bytes > file_bytes - s.offset))
                throw std::runtime_error("store file: a column points past the end");
        }
        return r;
    }

    /// `n` stored bytes from `off` into a blob, or throw. An offset past the
    /// end of the file is the shape a truncated or doctored file takes, and
    /// reading whatever is there instead would turn it into wrong numbers
    /// rather than an error.
    void read_stored(const BlobRef& r, std::uint64_t off, std::uint64_t n, void* into) const {
        if (n == 0) return;
        if (off > r.bytes || n > r.bytes - off ||
            r.offset > file_bytes || r.bytes > file_bytes - r.offset)
            throw std::runtime_error("store file: a column points past the end");
        if (mem != nullptr) {
            std::memcpy(into, mem + r.offset + off, static_cast<std::size_t>(n));
        } else if (fseek64(f, static_cast<std::int64_t>(base + r.offset + off), SEEK_SET) != 0 ||
                   std::fread(into, 1, static_cast<std::size_t>(n), f) != n) {
            throw std::runtime_error("store file: could not read a column");
        }
        g_bytes_read += n;
    }
    /*!
     * Bytes `[off, off + n)` of a blob's DECODED content. A raw blob is read
     * in place, and only that range; a compressed one is fetched and decoded
     * whole, because a window of a compressed stream has no meaning of its
     * own, and the range is copied out of the result.
     */
    /// Bytes `[off, off + n)` of a blob's decoded content, across its segments.
    void read_range(const BlobRef& r, std::uint64_t off, std::uint64_t n, void* into) const {
        if (n == 0) return;
        if (r.parts.empty()) { read_part(r, off, n, into); return; }
        if (off > r.raw_bytes || n > r.raw_bytes - off)
            throw std::runtime_error("store file: a column is shorter than its record says");
        unsigned char* out = static_cast<unsigned char*>(into);
        std::size_t k = r.part_of(off);
        while (n > 0) {
            const BlobSegment s = r.part(k);
            BlobRef one;
            one.dictionary = r.dictionary;
            one.offset = s.offset; one.bytes = s.bytes; one.codec = s.codec;
            one.transform = s.transform; one.raw_bytes = s.raw_bytes;
            const std::uint64_t in_part = off - r.part_start(k);
            const std::uint64_t take = std::min<std::uint64_t>(n, s.raw_bytes - in_part);
            read_part(one, in_part, take, out);
            out += take; off += take; n -= take; ++k;
        }
    }
    /// The same, for a blob of one segment.
    void read_part(const BlobRef& r, std::uint64_t off, std::uint64_t n, void* into) const {
        if (n == 0) return;
        if (r.codec == kCodecNone && r.transform == 0) { read_stored(r, off, n, into); return; }
        if (off > r.raw_bytes || n > r.raw_bytes - off)
            throw std::runtime_error("store file: a column is shorter than its record says");
        if (r.offset > file_bytes || r.bytes > file_bytes - r.offset)
            throw std::runtime_error("store file: a column points past the end");
        if (r.transform == kTransformHuffman) {
            if (r.codec != kCodecNone) throw std::runtime_error("store file: invalid Huffman segment");
            thread_local std::vector<unsigned char> huffman_buffer;
            const unsigned char* src = nullptr;
            if (mem != nullptr) {
                src = mem + r.offset;
                g_bytes_read += r.bytes;
            } else {
                huffman_buffer.resize(static_cast<std::size_t>(r.bytes));
                read_stored(r, 0, r.bytes, huffman_buffer.data());
                src = huffman_buffer.data();
            }
            huffman_decode(src, static_cast<std::size_t>(r.bytes), off, n,
                           static_cast<unsigned char*>(into));
            return;
        }
        if (r.transform == kTransformOffsets) {
            if (r.codec != kCodecNone || off % 8 != 0 || n % 8 != 0)
                throw std::runtime_error("store file: invalid compact offsets");
            thread_local std::vector<unsigned char> offsets_buffer;
            const unsigned char* src = nullptr;
            if (mem != nullptr) {
                src = mem + r.offset;
                g_bytes_read += r.bytes;
            } else {
                offsets_buffer.resize(static_cast<std::size_t>(r.bytes));
                read_stored(r, 0, r.bytes, offsets_buffer.data());
                src = offsets_buffer.data();
            }
            decode_offsets(src, static_cast<std::size_t>(r.bytes), off / 8, n / 8,
                           static_cast<std::uint64_t*>(into));
            return;
        }
        if ((r.transform & 0xF0) == kTransformPack) {
            // Fixed-width bits: decode the range asked for, nothing else.
            const unsigned bits = r.transform & 0x0F;
            if (r.codec != kCodecNone || bits == 0 || bits > 7 ||
                r.bytes != (r.raw_bytes * bits + 7) / 8)
                throw std::runtime_error("store file: invalid packed column");
            thread_local std::vector<unsigned char> packed_buffer;
            const std::uint64_t first_byte = off * bits / 8;
            const std::uint64_t last_byte = std::min<std::uint64_t>(r.bytes, ((off + n) * bits + 7) / 8);
            const unsigned char* src = nullptr;
            if (mem != nullptr) {
                src = mem + r.offset + first_byte;
                g_bytes_read += last_byte - first_byte;
            } else {
                // only the bytes the range covers
                packed_buffer.resize(static_cast<std::size_t>(last_byte - first_byte));
                read_stored(r, first_byte, last_byte - first_byte, packed_buffer.data());
                src = packed_buffer.data();
            }
            // relative to the first byte: value `off` starts at bit (off * bits) % 8
            bit_unpack(src, static_cast<std::size_t>(last_byte - first_byte), bits,
                       0, n, static_cast<unsigned char*>(into), (off * bits) % 8);
            return;
        }
        // A mapped store decodes from the map; the buffers are per thread and
        // kept, so a run of small segment reads (random rows) allocates once.
        thread_local std::vector<unsigned char> stored_buffer, raw_buffer;
        const unsigned char* stored = nullptr;
        if (mem != nullptr) {
            stored = mem + r.offset;
            g_bytes_read += r.bytes;
        } else {
            stored_buffer.resize(static_cast<std::size_t>(r.bytes));
            read_stored(r, 0, r.bytes, stored_buffer.data());
            stored = stored_buffer.data();
        }
        std::vector<unsigned char>& raw = raw_buffer;
        if (r.codec != kCodecNone) {
            if (r.codec >= kCodecCount)
                throw std::runtime_error("store file: a column uses a codec this reader does not know");
            const std::string name = kCodecNames[r.codec];
            if (!can_decompress(name))
                throw std::runtime_error("store file: a column is compressed with " + name +
                                         ", and no " + name + " decoder is available");
            const bool ok = (r.dictionary != nullptr && !r.dictionary->empty())
                    ? decompress_with_dictionary(name, stored, static_cast<std::size_t>(r.bytes),
                                                 static_cast<std::size_t>(r.raw_bytes), *r.dictionary, raw)
                    : decompress_bytes(name, stored, static_cast<std::size_t>(r.bytes),
                                       static_cast<std::size_t>(r.raw_bytes), raw);
            if (!ok || raw.size() != r.raw_bytes)
                throw std::runtime_error("store file: a " + name + " stream is corrupt");
        } else {
            raw.assign(stored, stored + r.bytes);
        }
        if (raw.size() != r.raw_bytes)
            throw std::runtime_error("store file: a column is shorter than its record says");
        if (r.transform != 0) {
            const std::size_t width = r.transform & 0x0F;
            const std::uint8_t kind = static_cast<std::uint8_t>(r.transform & 0xF0);
            if ((width != 2 && width != 4 && width != 8) || raw.size() % width != 0)
                throw std::runtime_error("store file: invalid transform width");
            if (kind == kTransformDelta) {
                delta_decode(raw.data(), raw.size(), width);
            } else if (kind == kTransformShuffle) {
                std::vector<unsigned char> tmp(raw.size());
                unshuffle(raw.data(), tmp.data(), raw.size(), width);
                raw.swap(tmp);
            } else {
                throw std::runtime_error("store file: a column uses a transform this reader does not know");
            }
        }
        std::memcpy(into, raw.data() + off, static_cast<std::size_t>(n));
        // Keep a segment's worth, not the largest legacy blob ever decoded.
        const std::size_t keep = std::size_t(32) << 20;
        if (raw_buffer.capacity() > keep) std::vector<unsigned char>().swap(raw_buffer);
        if (stored_buffer.capacity() > keep) std::vector<unsigned char>().swap(stored_buffer);
    }
    /// A whole blob, decoded.
    std::vector<unsigned char> read(const BlobRef& r) const {
        std::vector<unsigned char> out(static_cast<std::size_t>(inside(r).raw_bytes));
        read_range(r, 0, r.raw_bytes, out.data());
        return out;
    }
};

/// Whether to read a column's data at all, for the partial form.
struct ColumnFilter {
    bool everything = true;
    const std::vector<std::string>* wanted = nullptr;

    bool operator()(const std::string& name) const {
        if (everything) return true;
        for (const std::string& w : *wanted) if (w == name) return true;
        return false;
    }
};

/*!
 * \brief Which rows to read, and how much of a column that turns out to be.
 *
 * A node applies this to its own length: a group shorter than `first` comes
 * back empty rather than throwing, because the tree is one file and its tables
 * need not agree on how long they are.
 */
struct RowRange {
    bool everything = true;
    std::uint64_t first = 0;
    std::uint64_t count = 0;      ///< 0 with `everything` false means "to the end"

    /// How many of `have` rows this range selects, and where it starts.
    std::uint64_t take(std::uint64_t have) const {
        if (everything) return have;
        if (first >= have) return 0;
        const std::uint64_t left = have - first;
        return count == 0 || count > left ? left : count;
    }
    std::uint64_t start() const { return everything ? 0 : first; }
};

/// The part of a fixed-width blob that holds rows [first, first + n).

/*!
 * \brief Bits [first, first + count) of a bit-packed blob, repacked from bit 0.
 *
 * Only the words the range falls in are read, which is the point -- but a range
 * that does not start on a word boundary has to be shifted down, so the result
 * is a new buffer rather than the file's own bytes.
 */
std::vector<std::uint64_t> read_bits(const Blobs& blobs, const BlobRef& r,
                                     std::uint64_t first, std::uint64_t count) {
    const std::size_t out_words = static_cast<std::size_t>((count + 63) / 64);
    std::vector<std::uint64_t> out(out_words, 0);
    if (count == 0) return out;

    const std::uint64_t first_word = first / 64;
    const std::uint64_t last_word = (first + count + 63) / 64;
    const std::uint64_t have_words = r.raw_bytes / 8;
    if (first_word >= have_words) return out;
    const std::uint64_t stop = last_word < have_words ? last_word : have_words;

    std::vector<std::uint64_t> raw(static_cast<std::size_t>(stop - first_word));
    blobs.read_range(r, first_word * 8, (stop - first_word) * 8, raw.data());

    const unsigned shift = static_cast<unsigned>(first % 64);
    for (std::size_t w = 0; w < out_words; w++) {
        std::uint64_t lo = w < raw.size() ? raw[w] : 0;
        std::uint64_t value = shift == 0 ? lo : (lo >> shift);
        if (shift != 0 && w + 1 < raw.size()) value |= raw[w + 1] << (64 - shift);
        out[w] = value;
    }
    // Whatever the last word carried past the end of the range is not part of
    // it; a mask that kept those bits would report rows that were not asked for.
    const unsigned tail = static_cast<unsigned>(count % 64);
    if (tail != 0) out[out_words - 1] &= (1ULL << tail) - 1;
    return out;
}

void read_node(Reader& dir, const Blobs& blobs, DataStore& store,
               const ColumnFilter& want, const RowRange& rows) {
    const GroupLevel level(dir);
    store.set_label(dir.str());
    const std::uint64_t node_rows = dir.u64();
    const std::uint64_t take = rows.take(node_rows);
    const std::uint64_t from = rows.start();
    store.set_n_rows(static_cast<std::size_t>(take));

    const std::uint64_t row_bits = dir.u64();
    const BlobRef row_blob = dir.blob();
    if (row_bits > 0) {
        if (row_bits / 8 > blobs.inside(row_blob).raw_bytes)
            throw std::runtime_error("store file: the row selection is shorter than its record says");
        // A selection covers the rows it has; one shorter than the table selects none beyond.
        const std::uint64_t left = row_bits > from ? row_bits - from : 1;
        const std::uint64_t bits = rows.everything ? row_bits : std::min(take, left);
        std::vector<std::uint64_t> words = read_bits(blobs, row_blob, from, bits);
        if (bits > 0)
            store.set_row_mask_bits(words.data(), static_cast<std::size_t>(bits));
    }

    const std::uint32_t n_columns = dir.u32();
    std::uint64_t longest = row_bits;
    for (std::uint32_t c = 0; c < n_columns; c++) {
        const std::string name = dir.str();
        const std::uint8_t raw_type = dir.u8();
        const std::uint64_t n = dir.u64();
        longest = std::max(longest, n);
        const std::uint8_t flags = dir.u8();
        const BlobRef data_blob = dir.blob();
        BlobRef offsets_blob;
        if (flags & kColumnRagged) { offsets_blob = dir.blob(); read_row_starts(dir); }
        const std::uint64_t mask_bits = dir.u64();
        const BlobRef mask_blob = dir.blob();
        // Read even for a column about to be skipped: the directory is
        // positional, so not consuming it here misaligns every column after.
        // Version 3 holds msgpack in the slot version 2 held JSON text in.
        std::string meta;
        if (dir.version >= 2) {
            const std::string stored = dir.str();
            meta = dir.version >= 3
                       ? metadata_from_msgpack(
                             reinterpret_cast<const unsigned char*>(stored.data()),
                             stored.size())
                       : stored;
        }
        if (!known_column_type(raw_type))
            throw std::runtime_error("store file: unknown column type for '" + name + "'");
        const ColumnType type = static_cast<ColumnType>(raw_type);
        BlobRef dict_blob;
        if (type == ColumnType::String) dict_blob = dir.blob();
        read_extensions(dir, flags);
        if (!want(name)) continue;
        // A variable-length column has no DataStore form: StoreReader reads it.
        if (flags & kColumnRagged) continue;

        // A column's own length, not the node's: they agree in a file this
        // library wrote, and clamping to both costs nothing if they ever do not.
        const std::uint64_t got = rows.take(n);
        const std::uint64_t at = rows.start() < n ? rows.start() : n;

        // Before anything is sized by it. (Division: a product could overflow.)
        blobs.inside(data_blob);
        const std::uint64_t holds = type == ColumnType::Bool ? data_blob.raw_bytes / 8 * 64
                                  : data_blob.raw_bytes / (type == ColumnType::String ? 4 : element_bytes(type));
        if (n > holds || (flags & kColumnHasMask && mask_bits / 8 > blobs.inside(mask_blob).raw_bytes))
            throw std::runtime_error("store file: '" + name + "' is shorter than its record says");

        Column& column = store.column(store.add_column(name, type));
        if (!meta.empty()) column.set_metadata(meta);
        if (type == ColumnType::Bool) {
            std::vector<std::uint64_t> words = read_bits(blobs, data_blob, at, got);
            column.set_bits(words.data(), static_cast<std::size_t>(got));
        } else if (type == ColumnType::String) {
            // The whole dictionary, whatever the range: it is the labels, not
            // the rows, and is small by construction.
            const std::vector<unsigned char> raw = blobs.read(dict_blob);
            Reader d{raw.data(), raw.size(), 0};
            const std::uint32_t labels = d.u32();
            d.need(std::uint64_t(labels) * 4);             // the length of each, at least
            std::vector<std::string> dictionary(labels);
            for (std::string& s : dictionary) s = d.str();
            if (got > static_cast<std::uint64_t>(std::numeric_limits<int>::max()))
                throw std::runtime_error("store file: '" + name + "' has more rows of text than fit; read it in windows");
            column.set_dictionary(dictionary);
            std::vector<int> codes(static_cast<std::size_t>(got));
            blobs.read_range(data_blob, at * 4, got * 4, codes.data());
            for (int code : codes)
                if (code < 0 || static_cast<std::uint32_t>(code) >= labels)
                    throw std::runtime_error("store file: '" + name + "' refers to a text it does not hold");
            column.set_codes(codes.data(), static_cast<int>(got));
        } else {
            // Straight into the column's own buffer. resize_uninitialized does
            // not fill it first, so nothing is written twice.
            column.resize_uninitialized(static_cast<std::size_t>(got));
            const std::size_t w = element_bytes(type);
            blobs.read_range(data_blob, at * w, got * w, column.data_ptr());
        }

        if (flags & kColumnHasMask) {
            const std::uint64_t bits = rows.everything ? mask_bits : got;
            std::vector<std::uint64_t> words = read_bits(blobs, mask_blob, at, bits);
            column.set_mask_bits(words.data(), static_cast<std::size_t>(bits));
        }
    }

    // A selection takes a bit a row, so a count that nothing in the table bears out costs memory.
    if (node_rows > longest && node_rows >> 32 != 0)
        throw std::runtime_error("store file: the number of rows is damaged");

    const std::uint32_t n_groups = dir.u32();
    for (std::uint32_t g = 0; g < n_groups; g++) {
        const std::string name = dir.str();
        read_node(dir, blobs, store.add_group(name), want, rows);
    }
}

/// Open a file and read its directory, or throw saying why not.
struct OpenStore {
    StoreHandle f;
    std::vector<unsigned char> directory;
    std::uint64_t file_bytes = 0;
    std::uint64_t base = 0;
    std::uint32_t format_version = kVersion;

    /// The store's bytes when it was handed over in memory; null for a file.
    const unsigned char* mem = nullptr;

    /// A store in memory: the same checks as for a file, over a buffer.
    OpenStore(const unsigned char* bytes, std::size_t n) : mem(bytes) {
        const std::string filename = "a store in memory";
        if (bytes == nullptr || n < kHeaderBytes ||
            std::memcmp(bytes, kStoreMagic, kMagicBytes) != 0)
            throw std::runtime_error(filename + " is not a store file");
        std::uint32_t version, flags, checksum;
        std::uint64_t dir_offset, dir_bytes, declared;
        std::memcpy(&version, bytes + 8, 4);
        std::memcpy(&flags, bytes + 12, 4);
        std::memcpy(&dir_offset, bytes + 16, 8);
        std::memcpy(&dir_bytes, bytes + 24, 8);
        std::memcpy(&declared, bytes + 32, 8);
        std::memcpy(&checksum, bytes + 40, 4);
        format_version = version;
        if (version > kVersion)
            throw std::runtime_error(filename + " was written by a newer store writer"
                                     " (store format version " +
                                     std::to_string(version) + ")");
        if (((flags & kFlagLittleEndian) != 0) != host_is_little_endian())
            throw std::runtime_error(filename + " was written on a machine of the"
                                     " opposite byte order, which is not supported");
        file_bytes = n;
        if (declared != file_bytes)
            throw std::runtime_error(filename + " is truncated or was appended to");
        if (dir_offset < kHeaderBytes || dir_offset > file_bytes ||
            dir_bytes > file_bytes - dir_offset)
            throw std::runtime_error(filename + " has no directory where it says");
        directory.assign(bytes + dir_offset, bytes + dir_offset + dir_bytes);
        if (fnv1a(directory.data(), directory.size()) != checksum)
            throw std::runtime_error(filename + ": the directory is corrupt");
    }

    OpenStore(const std::string& filename, std::uint64_t base_ = 0,
              std::uint64_t region = 0)
            : f(filename.c_str(), "rb"), base(base_) {
        if (!f.ok()) throw std::runtime_error("cannot open " + filename);
        if (base != 0 && fseek64(f.get(), static_cast<std::int64_t>(base), SEEK_SET) != 0)
            throw std::runtime_error(filename + " is shorter than the store in it");

        unsigned char head[kHeaderBytes];
        if (std::fread(head, 1, kHeaderBytes, f.get()) != kHeaderBytes ||
            std::memcmp(head, kStoreMagic, kMagicBytes) != 0)
            throw std::runtime_error(filename + " is not a store file");

        std::uint32_t version, flags, checksum;
        std::uint64_t dir_offset, dir_bytes, declared;
        std::memcpy(&version, head + 8, 4);
        std::memcpy(&flags, head + 12, 4);
        std::memcpy(&dir_offset, head + 16, 8);
        std::memcpy(&dir_bytes, head + 24, 8);
        std::memcpy(&declared, head + 32, 8);
        std::memcpy(&checksum, head + 40, 4);

        format_version = version;
        if (version > kVersion)
            throw std::runtime_error(filename + " was written by a newer store writer"
                                     " (store format version " +
                                     std::to_string(version) + ")");
        // Byte order is recorded rather than converted. Swapping on the way in
        // would put back the conversion layer this format exists to avoid, and
        // no machine this runs on is big-endian.
        if (((flags & kFlagLittleEndian) != 0) != host_is_little_endian())
            throw std::runtime_error(filename + " was written on a machine of the"
                                     " opposite byte order, which is not supported");

        std::fseek(f.get(), 0, SEEK_END);
        const std::uint64_t whole = static_cast<std::uint64_t>(ftell64(f.get()));
        if (base > whole || (region != 0 && region > whole - base))
            throw std::runtime_error(filename + " is shorter than the store in it");
        file_bytes = region != 0 ? region : (whole > base ? whole - base : 0);
        if (declared != file_bytes)
            throw std::runtime_error(filename + " is truncated or was appended to");
        if (dir_offset < kHeaderBytes || dir_offset > file_bytes ||
            dir_bytes > file_bytes - dir_offset)
            throw std::runtime_error(filename + " has no directory where it says");

        directory.resize(static_cast<std::size_t>(dir_bytes));
        if (fseek64(f.get(), static_cast<std::int64_t>(base + dir_offset), SEEK_SET) != 0 ||
            std::fread(directory.data(), 1, directory.size(), f.get()) != directory.size())
            throw std::runtime_error(filename + ": could not read the directory");
        if (fnv1a(directory.data(), directory.size()) != checksum)
            throw std::runtime_error(filename + ": the directory is corrupt");
    }
};

/// The paths of a node and its descendants, without touching any blob.
void walk_paths(Reader& dir, const std::string& prefix,
                std::vector<std::string>& out, std::vector<std::string>* columns,
                const std::string& want, bool here) {
    const GroupLevel level(dir);
    dir.str();                                       // label
    dir.u64();                                       // n_rows
    dir.u64(); dir.blob();                           // row mask
    const std::uint32_t n_columns = dir.u32();
    for (std::uint32_t c = 0; c < n_columns; c++) {
        const std::string name = dir.str();
        const std::uint8_t type = dir.u8();
        dir.u64();
        const std::uint8_t flags = dir.u8();
        dir.blob();
        if (flags & kColumnRagged) { dir.blob(); read_row_starts(dir); }
        dir.u64(); dir.blob();
        // The description, in the same place the reader expects it, and never
        // decoded -- the slot is length-prefixed either way, so stepping over
        // it costs the same in v2 and v3. This walk touches no blob, but it
        // still has to step over every field: the directory is positional, and
        // one unconsumed slot here shifts every column and group after it.
        if (dir.version >= 2) dir.str();
        if (type == static_cast<std::uint8_t>(ColumnType::String)) dir.blob();
        read_extensions(dir, flags);
        if (columns != nullptr && here) columns->push_back(name);
    }
    const std::uint32_t n_groups = dir.u32();
    for (std::uint32_t g = 0; g < n_groups; g++) {
        const std::string name = dir.str();
        const std::string path = prefix.empty() ? name : prefix + "/" + name;
        out.push_back(path);
        walk_paths(dir, path, out, columns, want, path == want);
    }
}

/*!
 * \brief Leave `dir` positioned at the start of `want`'s node record.
 *
 * The same positional walk as walk_paths and for the same reason -- the
 * directory has no index, so reaching a node means stepping over every field of
 * every node before it. That costs a scan of the directory and not one byte of
 * payload, which is the whole point: the directory is a few kilobytes and the
 * groups it skips are gigabytes.
 *
 * Returns false when the path is not in the file, leaving `dir` wherever it
 * got to -- a caller that gets false must not go on to read.
 */
void skip_node(Reader& dir);

bool seek_to_group(Reader& dir, const std::string& prefix,
                   const std::string& want) {
    const GroupLevel level(dir);
    dir.str();                                       // label
    dir.u64();                                       // n_rows
    dir.u64(); dir.blob();                           // row mask
    const std::uint32_t n_columns = dir.u32();
    for (std::uint32_t c = 0; c < n_columns; c++) {
        dir.str();                                   // name
        const std::uint8_t type = dir.u8();
        dir.u64();
        const std::uint8_t flags = dir.u8();
        dir.blob();
        if (flags & kColumnRagged) { dir.blob(); read_row_starts(dir); }
        dir.u64(); dir.blob();
        if (dir.version >= 2) dir.str();
        if (type == static_cast<std::uint8_t>(ColumnType::String)) dir.blob();
        read_extensions(dir, flags);
    }
    const std::uint32_t n_groups = dir.u32();
    for (std::uint32_t g = 0; g < n_groups; g++) {
        const std::string name = dir.str();
        const std::string path = prefix.empty() ? name : prefix + "/" + name;
        if (path == want) return true;
        // `want` is under this child when it starts with the child's path AND
        // the next character is the separator -- not merely when it starts with
        // the name, or `results2` would be entered looking for `results/x`.
        if (want.size() > path.size() && want.compare(0, path.size(), path) == 0 &&
            want[path.size()] == '/') {
            return seek_to_group(dir, path, want);
        }
        skip_node(dir);
    }
    return false;
}

/// Step over one node and everything under it. \see seek_to_group
void skip_node(Reader& dir) {
    seek_to_group(dir, std::string(), std::string());
}

/// A leading and a trailing separator are optional, matching the tree walker.
std::string normalise_group(const std::string& group) {
    std::size_t b = 0, e = group.size();
    while (b < e && group[b] == '/') b++;
    while (e > b && group[e - 1] == '/') e--;
    return group.substr(b, e - b);
}

}  // namespace

namespace {

/// Header, blobs, directory, then the header again with the real offsets.
/// Shared by the by-name and the into-an-open-file forms.
bool emit_store(BlobStream& out, const DataStore& store, const CodecPlan& plan) {
    unsigned char head[kHeaderBytes];
    std::memset(head, 0, kHeaderBytes);
    out.bytes(head, kHeaderBytes);

    // A file with no codec is written exactly as version 3 was, byte for byte,
    // so every reader that opened those keeps opening these.
    Writer dir;
    dir.version = plan.uses_codec(store) ? kVersionCoded : kVersionRaw;
    write_node(out, dir, store, plan);

    out.pad_to_8();
    const std::uint64_t dir_offset = out.pos;
    out.bytes(dir.b.data(), dir.b.size());
    const std::uint64_t file_bytes = out.pos;

    const std::uint32_t version = dir.version;
    const std::uint32_t flags = host_is_little_endian() ? kFlagLittleEndian : 0;
    const std::uint64_t dir_bytes = dir.b.size();
    const std::uint32_t checksum = fnv1a(dir.b.data(), dir.b.size());
    std::memcpy(head, kStoreMagic, kMagicBytes);
    std::memcpy(head + 8, &version, 4);
    std::memcpy(head + 12, &flags, 4);
    std::memcpy(head + 16, &dir_offset, 8);
    std::memcpy(head + 24, &dir_bytes, 8);
    std::memcpy(head + 32, &file_bytes, 8);
    std::memcpy(head + 40, &checksum, 4);

    if (fseek64(out.h, static_cast<std::int64_t>(out.base), SEEK_SET) != 0 ||
        std::fwrite(head, 1, kHeaderBytes, out.h) != kHeaderBytes)
        out.ok = false;
    if (out.ok && fseek64(out.h, static_cast<std::int64_t>(out.base + file_bytes),
                          SEEK_SET) != 0)
        out.ok = false;
    return out.ok;
}

}  // namespace

namespace {

/// The options as a plan, or false with the reason if the codec is not one
/// the format names or not one that is registered.
bool plan_for(const StoreOptions& options, CodecPlan* plan, std::string* why) {
    plan->codec = kCodecNone;
    plan->level = options.level;
    plan->transform = options.transform;
    plan->min_bytes = options.min_bytes;
    if (options.codec.empty()) return true;
    const std::uint8_t id = codec_id(options.codec);
    if (id == kCodecNone) {
        *why = "'" + options.codec + "' is not a codec the store format names";
        return false;
    }
    if (!can_compress(options.codec)) {
        *why = "no " + options.codec + " encoder is available";
        return false;
    }
    plan->codec = id;
    return true;
}

}  // namespace

std::uint64_t write_store_at(std::FILE* f, const DataStore& store,
                             const StoreOptions& options) {
    if (f == nullptr) return 0;
    CodecPlan plan;
    std::string why;
    if (!plan_for(options, &plan, &why)) {
        std::cerr << "store file: " << why << std::endl;
        return 0;
    }
    // A store embedded in a bigger container starts wherever that container is
    // already at, which on a large .pto is past the 2 GiB a 32-bit long holds.
    const std::int64_t here = ftell64(f);
    if (here < 0) return 0;
    BlobStream out(f, static_cast<std::uint64_t>(here));
    if (!emit_store(out, store, plan)) return 0;
    return out.pos;
}

std::uint64_t write_store_at(std::FILE* f, const DataStore& store) {
    return write_store_at(f, store, StoreOptions());
}

bool write_store(const std::string& filename, const DataStore& store) {
    return write_store(filename, store, StoreOptions());
}

bool write_store(const std::string& filename, const DataStore& store,
                 const StoreOptions& options) {
    CodecPlan plan;
    std::string why;
    if (!plan_for(options, &plan, &why)) {
        std::cerr << "store file: " << why << std::endl;
        return false;
    }
    // Beside the target, so the rename that follows stays on one filesystem and
    // is therefore atomic: a failure never leaves half a file where a good one
    // was.
    const std::string temp = filename + ".ptolib-tmp";

    StoreHandle owned(temp.c_str(), "wb");
    BlobStream out(owned.get(), 0);
    if (!out.ok) {
        std::cerr << "store file: could not create " << temp << std::endl;
        return false;
    }

    bool ok = emit_store(out, store, plan);
    if (!owned.close()) ok = false;

    if (ok && !detail::replace_file(temp, filename)) {
        std::cerr << "store file: could not rename " << temp << " over "
                  << filename << std::endl;
        ok = false;
    }
    if (!ok) std::remove(temp.c_str());
    return ok;
}

namespace {

/*!
 * \brief The one reader. Both knobs, both independent, both optional.
 *
 * The four public overloads are this call with two arguments set differently;
 * they were four copies of these six lines until the one combination that
 * mattered -- a column subset of a store embedded in a container -- turned out
 * to be the one nobody had written down.
 */
void read_open(DataStore& out, OpenStore& file, const std::string& filename,
               const ColumnFilter& want, const RowRange& rows,
               const std::string& group) {
    Reader dir{file.directory.data(), file.directory.size(), 0, file.format_version};
    Blobs blobs{file.f.get(), file.file_bytes, file.base, file.mem};
    out.release();

    const std::string path = normalise_group(group);
    if (!path.empty()) {
        // Seeking costs a scan of the directory and no payload at all, so the
        // groups stepped over are free however large they are.
        if (!seek_to_group(dir, std::string(), path))
            throw std::runtime_error("store file: no group '" + path + "' in " +
                                     filename);
    }
    read_node(dir, blobs, out, want, rows);
}

void read_region(DataStore& out, const std::string& filename,
                 std::uint64_t base, std::uint64_t bytes,
                 const ColumnFilter& want, const RowRange& rows,
                 const std::string& group = std::string()) {
    OpenStore file(filename, base, bytes);
    read_open(out, file, filename, want, rows, group);
}

}  // namespace

void read_store_into(DataStore& out, const unsigned char* bytes, std::size_t n) {
    OpenStore file(bytes, n);
    read_open(out, file, "a store in memory", ColumnFilter(), RowRange(), std::string());
}

void read_store_into(DataStore& out, const unsigned char* bytes, std::size_t n,
                     const std::vector<std::string>& columns,
                     std::uint64_t first_row, std::uint64_t n_rows,
                     const std::string& group) {
    ColumnFilter want;
    want.everything = columns.empty();
    want.wanted = &columns;
    RowRange rows;
    rows.everything = first_row == 0 && n_rows == 0;
    rows.first = first_row;
    rows.count = n_rows;
    OpenStore file(bytes, n);
    read_open(out, file, "a store in memory", want, rows, group);
}

std::vector<std::string> store_columns(const unsigned char* bytes, std::size_t n,
                                       const std::string& group) {
    std::vector<std::string> columns;
    try {
        OpenStore file(bytes, n);
        Reader dir{file.directory.data(), file.directory.size(), 0, file.format_version};
        std::vector<std::string> paths;
        walk_paths(dir, std::string(), paths, &columns, group, group.empty());
    } catch (const std::exception&) {
        return {};
    }
    return columns;
}

std::vector<std::string> store_groups(const unsigned char* bytes, std::size_t n) {
    std::vector<std::string> paths;
    try {
        OpenStore file(bytes, n);
        Reader dir{file.directory.data(), file.directory.size(), 0, file.format_version};
        walk_paths(dir, std::string(), paths, nullptr, std::string(), false);
    } catch (const std::exception&) {
        return {};
    }
    return paths;
}

std::uint32_t store_format_version(const std::string& filename) {
    StoreHandle f(filename.c_str(), "rb", false);
    if (!f.ok()) return 0;
    unsigned char head[kHeaderBytes];
    if (std::fread(head, 1, kHeaderBytes, f.get()) != kHeaderBytes ||
        std::memcmp(head, kStoreMagic, kMagicBytes) != 0)
        return 0;
    std::uint32_t version = 0;
    std::memcpy(&version, head + 8, 4);
    return version;
}

void read_store_into(DataStore& out, const std::string& filename) {
    read_region(out, filename, 0, 0, ColumnFilter(), RowRange());
}

void read_store_into(DataStore& out, const std::string& filename,
                     const std::vector<std::string>& columns) {
    ColumnFilter want;
    want.everything = false;
    want.wanted = &columns;
    read_region(out, filename, 0, 0, want, RowRange());
}

void read_store_into(DataStore& out, const std::string& filename,
                     std::uint64_t base, std::uint64_t bytes) {
    read_region(out, filename, base, bytes, ColumnFilter(), RowRange());
}

void read_store_into(DataStore& out, const std::string& filename,
                     std::uint64_t base, std::uint64_t bytes,
                     const std::vector<std::string>& columns) {
    ColumnFilter want;
    want.everything = false;
    want.wanted = &columns;
    read_region(out, filename, base, bytes, want, RowRange());
}

void read_store_into(DataStore& out, const std::string& filename,
                     std::uint64_t base, std::uint64_t bytes,
                     const std::vector<std::string>& columns,
                     std::uint64_t first_row, std::uint64_t n_rows,
                     const std::string& group) {
    ColumnFilter want;
    // An empty list here means every column, not none: the row range is what
    // the caller came for, and asking for a window of nothing is not a thing
    // anyone means.
    want.everything = columns.empty();
    want.wanted = &columns;
    RowRange rows;
    rows.everything = false;
    rows.first = first_row;
    rows.count = n_rows;
    read_region(out, filename, base, bytes, want, rows, group);
}

void read_store_into(DataStore& out, const std::string& filename,
                     const std::string& group) {
    read_region(out, filename, 0, 0, ColumnFilter(), RowRange(), group);
}

bool store_has(const std::string& filename, const std::string& group) {
    const std::string path = normalise_group(group);
    try {
        OpenStore file(filename, 0, 0);
        if (path.empty()) return true;              // the root is always there
        Reader dir{file.directory.data(), file.directory.size(), 0,
                   file.format_version};
        return seek_to_group(dir, std::string(), path);
    } catch (const std::exception&) {
        // Probing a file that is not one of ours is a normal thing to do, and
        // the same silence hdf5_table_has answers with.
        return false;
    }
}

std::uint64_t store_bytes_read() { return g_bytes_read; }

// ===========================================================================
// StoreWriter -- a store written column by column, in bounded memory
// ===========================================================================

struct StoreWriter::Impl {
    struct Col {
        std::string name;
        ColumnType type = ColumnType::UInt8;
        bool ragged = false;
        std::uint8_t codec = kCodecNone;
        std::string meta;
        std::size_t width = 1;
        std::vector<unsigned char> buf;        // values not yet written
        BlobRef data;
        std::uint64_t n_values = 0;
        std::uint64_t n_rows = 0;
        std::vector<std::uint64_t> obuf;       // ragged: offsets not yet written
        BlobRef offsets;
        std::vector<std::uint64_t> row_starts; // ragged: first row of each values segment
        std::uint64_t buf_first_row = 0;       // ragged: first row in `buf`
        std::size_t segment_bytes = 0;         // of its values
        unsigned bits = 0;                     // UInt8 packed to this many bits; 0: not
        int level = 0;                         // the level it belongs to
        bool extent = false;                   // a child level's extent: offsets only
        bool huffman = false;                  // UInt8 values Huffman-coded
        int reference = -1;                    // rows as scripts against this column's rows
        LiteralCode lit;                       // how the scripts' literals are written
        std::size_t dictionary_bytes = 0;      // train a codec dictionary of this size
        bool dictionary_tried = false;
        std::vector<unsigned char> dictionary;
        std::vector<std::size_t> sample_sizes; // rows of the first segment: the training samples
        std::vector<unsigned char> depth;      // reference depth of this parent's rows so far
        std::uint64_t depth_first = ~std::uint64_t(0);
        bool zone_map = false;                 // record min/max per data segment
        std::vector<ZoneBounds> zone;
    };
    struct Level {
        std::string name;
        int parent = -1;
        int extent = -1;                       // its extent column, in the parent
        std::uint64_t parent_first = 0;        // the current parent row's first child row
    };
    std::vector<Level> levels = std::vector<Level>(1);   // 0: the root


    std::string filename, temp;
    std::unique_ptr<StoreHandle> file;
    detail::PtoStoreStream pto;   // the container form: an object at its tail
    bool in_container = false;
    std::uint64_t uid = 0;
    std::unique_ptr<BlobStream> out;
    CodecPlan plan;
    std::size_t segment_bytes = 0;
    std::vector<Col> cols;
    bool closed = false;

    Col& col(int k) {
        if (closed) throw std::runtime_error("StoreWriter: the store is already closed");
        if (k < 0 || static_cast<std::size_t>(k) >= cols.size())
            throw std::runtime_error("StoreWriter: no column " + std::to_string(k));
        return cols[static_cast<std::size_t>(k)];
    }
    void write_part(BlobRef& blob, const unsigned char* bytes, std::size_t n,
                    std::uint8_t codec, ColumnType type, unsigned bits = 0,
                    bool huffman = false) {
        if (n == 0) return;
        if (huffman) {
            std::vector<unsigned char> coded;
            // kept only when smaller than what would be stored otherwise
            const std::size_t otherwise = bits ? (n * bits + 7) / 8 : n;
            if (std::uint64_t(n) < (std::uint64_t(1) << 32) && huffman_encode(bytes, n, coded) && coded.size() < otherwise) {
                const BlobRef r = out->blob(coded.data(), coded.size());
                BlobSegment seg;
                seg.offset = r.offset; seg.bytes = r.bytes; seg.codec = kCodecNone;
                seg.transform = kTransformHuffman;
                seg.raw_bytes = n;
                blob.add_part(seg);
                uses_version6 = true;
                return;
            }
        }
        if (bits != 0) {
            std::vector<unsigned char> packed;
            if (!bit_pack(bytes, n, bits, packed))
                throw std::runtime_error("StoreWriter: a value does not fit in " +
                                         std::to_string(bits) + " bits");
            const BlobRef r = out->blob(packed.data(), packed.size());
            BlobSegment seg;
            seg.offset = r.offset; seg.bytes = r.bytes; seg.codec = kCodecNone;
            seg.transform = static_cast<std::uint8_t>(kTransformPack | bits);
            seg.raw_bytes = n;
            blob.add_part(seg);
            return;
        }
        std::size_t twidth = 0;
        const std::uint8_t transform = plan.transform ? transform_for(type, &twidth) : 0;
        const BlobRef r = out->coded_blob(bytes, n, codec, plan.level, transform, twidth,
                                          plan.min_bytes);
        BlobSegment seg;
        seg.offset = r.offset; seg.bytes = r.bytes; seg.codec = r.codec;
        seg.transform = r.transform; seg.raw_bytes = r.raw_bytes;
        blob.add_part(seg);
    }
    void flush_values(Col& c, bool final_flush = false) {
        if (c.extent || c.buf.empty()) return;
        if (c.dictionary_bytes && !c.dictionary_tried) {
            // Gather rows to train on first: ~64 x the dictionary, at most 8 MB,
            // then write what was gathered as ordinary segments.
            const std::size_t target = std::min<std::size_t>(std::max<std::size_t>(64 * c.dictionary_bytes, 1 << 20),
                                                             std::size_t(8) << 20);
            if (!final_flush && c.buf.size() < target) return;
            c.dictionary_tried = true;
            // a dictionary at most an eighth of what it learns from: ZDICT
            // faults on less, and a small column would not repay a large one
            const std::size_t capacity = std::min(c.dictionary_bytes, c.buf.size() / 8);
            if (c.sample_sizes.size() >= 16 && capacity >= 256)
                train_dictionary(kCodecNames[c.codec], c.buf.data(), c.sample_sizes.data(),
                                 c.sample_sizes.size(), capacity, c.dictionary);
            if (!c.dictionary.empty()) uses_version6 = true;
            // the gathered rows, split into segments at row boundaries
            std::vector<unsigned char> gathered;
            gathered.swap(c.buf);
            std::vector<std::size_t> sizes;
            sizes.swap(c.sample_sizes);
            std::size_t at = 0, rows_done = 0;
            const std::uint64_t first_row = c.buf_first_row;
            while (at < gathered.size()) {
                std::size_t end = at, rows = 0;
                while (rows_done + rows < sizes.size() &&
                       (end == at || end - at + sizes[rows_done + rows] <= c.segment_bytes)) {
                    end += sizes[rows_done + rows];
                    ++rows;
                }
                c.buf.assign(gathered.begin() + static_cast<std::ptrdiff_t>(at),
                             gathered.begin() + static_cast<std::ptrdiff_t>(end));
                c.buf_first_row = first_row + rows_done;
                const std::uint64_t n_rows = c.n_rows;
                c.n_rows = c.buf_first_row + rows;   // what the segment's end reports
                flush_values(c);
                c.n_rows = n_rows;
                at = end;
                rows_done += rows;
            }
            c.buf.clear();
            c.buf_first_row = c.n_rows;
            return;
        }
        if (!c.dictionary.empty()) {
            if (c.ragged) c.row_starts.push_back(c.buf_first_row);
            if (c.zone_map) {
                ZoneBounds z{0, 0};
                value_bounds(c.type, c.buf.data(), c.buf.size() / c.width, &z);
                c.zone.push_back(z);
            }
            std::vector<unsigned char> packed;
            BlobSegment seg;
            if (compress_with_dictionary(kCodecNames[c.codec], c.buf.data(), c.buf.size(), plan.level,
                                         c.dictionary, packed) && packed.size() < c.buf.size()) {
                const BlobRef r = out->blob(packed.data(), packed.size());
                seg.offset = r.offset; seg.bytes = r.bytes; seg.codec = c.codec;
            } else {
                const BlobRef r = out->blob(c.buf.data(), c.buf.size());
                seg.offset = r.offset; seg.bytes = r.bytes; seg.codec = kCodecNone;
            }
            seg.transform = 0;
            seg.raw_bytes = c.buf.size();
            c.data.add_part(seg);
            c.buf.clear();
            c.buf_first_row = c.n_rows;
            return;
        }
        if (c.zone_map) {
            ZoneBounds z{0, 0};
            value_bounds(c.type, c.buf.data(), c.buf.size() / c.width, &z);
            c.zone.push_back(z);
        }
        if (c.ragged) c.row_starts.push_back(c.buf_first_row);
        write_part(c.data, c.buf.data(), c.buf.size(), c.codec, c.type, c.bits, c.huffman);
        c.buf.clear();
        c.buf_first_row = c.n_rows;
    }
    void flush_offsets(Col& c) {
        // Offsets take no codec: a row lookup must never decode a segment.
        // Compact (format 6) they are ~1.5 bytes a row and still decode per
        // block; raw they are 8 bytes and read in place.
        std::vector<unsigned char> compact;
        if (compact_offsets && !c.obuf.empty() && encode_offsets(c.obuf.data(), c.obuf.size(), compact)) {
            const BlobRef r = out->blob(compact.data(), compact.size());
            BlobSegment seg;
            seg.offset = r.offset; seg.bytes = r.bytes; seg.codec = kCodecNone;
            seg.transform = kTransformOffsets;
            seg.raw_bytes = c.obuf.size() * 8;
            c.offsets.add_part(seg);
            uses_version6 = true;
        } else {
            write_part(c.offsets, reinterpret_cast<const unsigned char*>(c.obuf.data()),
                       c.obuf.size() * 8, kCodecNone, ColumnType::UInt64);
        }
        c.obuf.clear();
    }
    bool compact_offsets = true;
    bool uses_version6 = false;
    void append_raw_row(Col& c, const void* values, std::uint64_t n);
    /// Rows of \p c already under the current parent row of its level.
    std::size_t rows_in_parent(Col& c) {
        const std::uint64_t first = levels[static_cast<std::size_t>(c.level)].parent_first;
        if (c.depth_first != first) { c.depth.clear(); c.depth_first = first; }
        return static_cast<std::size_t>(c.n_rows - first);
    }
    void note_depth(Col& c, unsigned depth) {
        rows_in_parent(c);
        c.depth.push_back(static_cast<unsigned char>(depth));
    }
};

StoreWriter::StoreWriter(const std::string& filename, const StoreOptions& options,
                         std::size_t segment_bytes)
        : impl_(new Impl) {
    std::string why;
    if (!plan_for(options, &impl_->plan, &why)) throw std::runtime_error("StoreWriter: " + why);
    impl_->filename = filename;
    impl_->temp = filename + ".ptolib-tmp";
    impl_->segment_bytes = std::max<std::size_t>(segment_bytes, 4096);
    impl_->file.reset(new StoreHandle(impl_->temp.c_str(), "wb"));
    if (!impl_->file->ok()) throw std::runtime_error("StoreWriter: could not create " + impl_->temp);
    impl_->out.reset(new BlobStream(impl_->file->get(), 0));
    unsigned char head[kHeaderBytes];
    std::memset(head, 0, kHeaderBytes);
    impl_->out->bytes(head, kHeaderBytes);   // completed at close
}

StoreWriter::StoreWriter(File& container, const std::string& kind, const std::string& name,
                         const StoreOptions& options, std::size_t segment_bytes)
        : impl_(new Impl) {
    std::string why;
    if (!plan_for(options, &impl_->plan, &why)) throw std::runtime_error("StoreWriter: " + why);
    impl_->filename = container.filename() + ": " + name;
    impl_->segment_bytes = std::max<std::size_t>(segment_bytes, 4096);
    if (!detail::PtoStoreStream::begin(container, kind, name, &impl_->pto))
        throw std::runtime_error("StoreWriter: " + container.error());
    impl_->in_container = true;
    std::FILE* h = impl_->pto.handle();
    const std::uint64_t base = impl_->pto.payload();
    if (fseek64(h, static_cast<std::int64_t>(base), SEEK_SET) != 0) {
        impl_->pto.abandon();
        throw std::runtime_error("StoreWriter: could not seek in " + container.filename());
    }
    impl_->out.reset(new BlobStream(h, base));
    unsigned char head[kHeaderBytes];
    std::memset(head, 0, kHeaderBytes);
    impl_->out->bytes(head, kHeaderBytes);   // completed at close
}

StoreWriter::~StoreWriter() {
    if (impl_ && !impl_->closed) {
        if (impl_->in_container) { impl_->pto.abandon(); return; }
        if (impl_->file) impl_->file->close();
        std::remove(impl_->temp.c_str());
    }
}

std::uint64_t StoreWriter::uid() const { return impl_->uid; }

int StoreWriter::add_column(const std::string& name, ColumnType type, bool ragged,
                            const std::string& codec, std::size_t segment_bytes, int level) {
    if (impl_->closed) throw std::runtime_error("StoreWriter: the store is already closed");
    if (level < 0 || static_cast<std::size_t>(level) >= impl_->levels.size())
        throw std::runtime_error("StoreWriter: no level " + std::to_string(level));
    for (const Impl::Level& l : impl_->levels)
        if (l.parent == level && l.name == name)
            throw std::runtime_error("StoreWriter: '" + name + "' names a level there");
    if (type == ColumnType::Bool || type == ColumnType::String)
        throw std::runtime_error("StoreWriter: column '" + name +
                                 "': Bool and String are not streamed; text is a ragged UInt8 column");
    for (const Impl::Col& c : impl_->cols)
        if (c.name == name && c.level == level)
            throw std::runtime_error("StoreWriter: column '" + name + "' exists");
    Impl::Col c;
    c.name = name;
    c.level = level;
    c.type = type;
    c.ragged = ragged;
    c.width = element_bytes(type);
    c.codec = codec.empty() ? impl_->plan.codec
            : (codec == "none" || codec == "raw") ? kCodecNone : codec_id(codec);
    if (!codec.empty() && codec != "none" && codec != "raw" && c.codec == kCodecNone)
        throw std::runtime_error("StoreWriter: unknown codec '" + codec + "'");
    c.segment_bytes = segment_bytes == 0 ? impl_->segment_bytes
                                         : std::max<std::size_t>(segment_bytes, 4096);
    if (ragged) c.obuf.push_back(0);
    impl_->cols.push_back(c);
    return static_cast<int>(impl_->cols.size()) - 1;
}

void StoreWriter::set_compact_offsets(bool compact) { impl_->compact_offsets = compact; }

int StoreWriter::add_level(const std::string& name, int parent) {
    if (impl_->closed) throw std::runtime_error("StoreWriter: the store is already closed");
    if (parent < 0 || static_cast<std::size_t>(parent) >= impl_->levels.size())
        throw std::runtime_error("StoreWriter: no level " + std::to_string(parent));
    if (name.empty() || name.find('/') != std::string::npos)
        throw std::runtime_error("StoreWriter: a level needs a name without '/'");
    for (const Impl::Level& l : impl_->levels)
        if (l.parent == parent && l.name == name)
            throw std::runtime_error("StoreWriter: level '" + name + "' exists");
    for (const Impl::Col& c : impl_->cols)
        if (c.level == parent && c.name == name)
            throw std::runtime_error("StoreWriter: '" + name + "' names a column there");
    Impl::Col c;   // the extent: offsets only, in the parent level
    c.name = name;
    c.type = ColumnType::UInt8;
    c.ragged = true;
    c.extent = true;
    c.level = parent;
    c.codec = kCodecNone;
    c.segment_bytes = impl_->segment_bytes;
    c.obuf.push_back(0);
    impl_->cols.push_back(c);
    Impl::Level l;
    l.name = name;
    l.parent = parent;
    l.extent = static_cast<int>(impl_->cols.size()) - 1;
    impl_->levels.push_back(l);
    impl_->uses_version6 = true;
    return static_cast<int>(impl_->levels.size()) - 1;
}

void StoreWriter::set_zone_map(int column, bool record) {
    Impl::Col& c = impl_->col(column);
    if (c.extent) throw std::runtime_error("StoreWriter: '" + c.name + "' is a level");
    if (c.n_values != 0 || !c.buf.empty())
        throw std::runtime_error("StoreWriter: '" + c.name + "': ask for a zone map before appending");
    c.zone_map = record;
    if (record) impl_->uses_version6 = true;
}

void StoreWriter::set_huffman(int column, bool coded) {
    Impl::Col& c = impl_->col(column);
    if (c.type != ColumnType::UInt8 || c.extent)
        throw std::runtime_error("StoreWriter: '" + c.name + "': Huffman coding is for UInt8 values");
    if (c.n_values != 0 || !c.buf.empty())
        throw std::runtime_error("StoreWriter: '" + c.name + "': set Huffman coding before appending");
    c.huffman = coded;
    if (coded) c.codec = kCodecNone;
}

void StoreWriter::cut() {
    if (impl_->closed) throw std::runtime_error("StoreWriter: the store is already closed");
    for (Impl::Col& c : impl_->cols) impl_->flush_values(c, true);
}

void StoreWriter::append_children(int level, std::uint64_t n) {
    if (level <= 0 || static_cast<std::size_t>(level) >= impl_->levels.size())
        throw std::runtime_error("StoreWriter: no child level " + std::to_string(level));
    Impl::Col& c = impl_->col(impl_->levels[static_cast<std::size_t>(level)].extent);
    impl_->levels[static_cast<std::size_t>(level)].parent_first = c.n_values;
    c.n_values += n;
    c.n_rows += 1;
    c.obuf.push_back(c.n_values);
    if (c.obuf.size() * 8 >= impl_->segment_bytes) impl_->flush_offsets(c);
}

void StoreWriter::set_bit_width(int column, unsigned bits) {
    Impl::Col& c = impl_->col(column);
    if (c.type != ColumnType::UInt8 || bits == 0 || bits > 7)
        throw std::runtime_error("StoreWriter: '" + c.name +
                                 "': bit packing is for UInt8 values of 1 to 7 bits");
    if (c.n_values != 0 || !c.buf.empty())
        throw std::runtime_error("StoreWriter: '" + c.name + "': set the bit width before appending");
    c.bits = bits;
    c.codec = kCodecNone;
}

void StoreWriter::set_metadata(int column, const std::string& json) {
    impl_->col(column).meta = json;
}

void StoreWriter::append(int column, const void* values, std::uint64_t n) {
    Impl::Col& c = impl_->col(column);
    if (c.ragged) throw std::runtime_error("StoreWriter: '" + c.name + "' is ragged; use append_row");
    const unsigned char* p = static_cast<const unsigned char*>(values);
    std::uint64_t left = n * c.width;
    // Segments hold whole values: the limit rounded down to the width.
    const std::size_t limit = c.segment_bytes / c.width * c.width;
    while (left > 0) {
        const std::size_t room = limit - c.buf.size();
        const std::size_t take = static_cast<std::size_t>(std::min<std::uint64_t>(left, room));
        c.buf.insert(c.buf.end(), p, p + take);
        p += take;
        left -= take;
        if (c.buf.size() >= limit) impl_->flush_values(c);
    }
    c.n_values += n;
    c.n_rows += n;
}

void StoreWriter::append_row(int column, const void* values, std::uint64_t n) {
    Impl::Col& c = impl_->col(column);
    if (!c.ragged) throw std::runtime_error("StoreWriter: '" + c.name + "' is not ragged; use append");
    if (c.extent) throw std::runtime_error("StoreWriter: '" + c.name + "' is a level; use append_children");
    if (c.reference >= 0) {
        const std::vector<unsigned char> script =
                literal_script(static_cast<const unsigned char*>(values), static_cast<std::size_t>(n), c.lit);
        impl_->note_depth(c, 0);
        impl_->append_raw_row(c, script.data(), script.size());
        return;
    }
    impl_->append_raw_row(c, values, n);
}

void StoreWriter::append_row_against(int column, const void* values, std::uint64_t n,
                                     const void* reference, std::uint64_t reference_n,
                                     const std::string& alignment, std::uint64_t sibling) {
    Impl::Col& c = impl_->col(column);
    if (c.reference < 0)
        throw std::runtime_error("StoreWriter: '" + c.name + "' references no column; use append_row");
    unsigned depth = 1;
    if (sibling) {
        const std::size_t here = impl_->rows_in_parent(c);
        if (sibling > here)
            throw std::runtime_error("StoreWriter: '" + c.name + "': no sibling that far back in this parent");
        depth = c.depth[here - static_cast<std::size_t>(sibling)] + 1u;
        if (depth > kMaxReferenceDepth)
            throw std::runtime_error("StoreWriter: '" + c.name + "': a reference chain deeper than " +
                                     std::to_string(kMaxReferenceDepth));
    }
    const unsigned char* v = static_cast<const unsigned char*>(values);
    std::vector<unsigned char> script = literal_script(v, static_cast<std::size_t>(n), c.lit);
    unsigned chosen = 0;
    if (!alignment.empty()) {
        const std::vector<unsigned char> edits = reference_script(
                v, static_cast<std::size_t>(n), static_cast<const unsigned char*>(reference),
                static_cast<std::size_t>(reference_n), alignment, c.lit, sibling);
        if (edits.size() < script.size()) { script = edits; chosen = depth; }
    }
    impl_->note_depth(c, chosen);
    impl_->append_raw_row(c, script.data(), script.size());
}

void StoreWriter::set_dictionary(int column, std::size_t dictionary_bytes) {
    Impl::Col& c = impl_->col(column);
    if (!c.ragged || c.extent || c.reference >= 0 || c.bits || c.huffman)
        throw std::runtime_error("StoreWriter: '" + c.name + "': a dictionary is for a ragged column's codec");
    if (c.codec == kCodecNone)
        throw std::runtime_error("StoreWriter: '" + c.name + "': a dictionary needs a codec");
    Codec codec;
    if (!find_codec(kCodecNames[c.codec], &codec) || !codec.train || !codec.compress_with)
        throw std::runtime_error("StoreWriter: '" + c.name + "': its codec trains no dictionary");
    if (c.n_values != 0 || !c.buf.empty())
        throw std::runtime_error("StoreWriter: '" + c.name + "': set the dictionary before appending");
    c.dictionary_bytes = std::max<std::size_t>(dictionary_bytes, 1024);
}

void StoreWriter::set_literal_frequencies(int column, const std::uint64_t* frequencies) {
    Impl::Col& c = impl_->col(column);
    if (c.reference < 0) throw std::runtime_error("StoreWriter: '" + c.name + "' references no column");
    if (c.n_values != 0 || !c.buf.empty())
        throw std::runtime_error("StoreWriter: '" + c.name + "': set the literal code before appending");
    unsigned char len[256];
    if (!huffman_lengths(frequencies, kHuffmanMaxBits, len))
        throw std::runtime_error("StoreWriter: no literal code of at most 12 bits for these frequencies");
    c.lit.set_lengths(len);
}

void StoreWriter::set_reference(int column, int reference, unsigned literal_bits) {
    Impl::Col& c = impl_->col(column);
    const Impl::Col& r = impl_->col(reference);
    if (!c.ragged || c.extent || c.type != ColumnType::UInt8 || !r.ragged || r.extent ||
        r.type != ColumnType::UInt8)
        throw std::runtime_error("StoreWriter: a reference joins two ragged UInt8 columns");
    if (c.level == 0 || impl_->levels[static_cast<std::size_t>(c.level)].parent != r.level)
        throw std::runtime_error("StoreWriter: '" + c.name + "' can reference a column of its parent level only");
    if (literal_bits == 0 || literal_bits > 8) throw std::runtime_error("StoreWriter: literals take 1 to 8 bits");
    if (c.n_values != 0 || !c.buf.empty())
        throw std::runtime_error("StoreWriter: '" + c.name + "': set the reference before appending");
    c.reference = reference;
    c.lit = LiteralCode();
    c.lit.w = literal_bits;
    c.bits = 0;
    c.huffman = false;
    impl_->uses_version6 = true;
}

void StoreWriter::Impl::append_raw_row(Col& c, const void* values, std::uint64_t n) {
    const std::uint64_t bytes = n * c.width;
    if (c.dictionary_bytes && !c.dictionary_tried) {
        // gathering training rows: no segment boundaries yet
        const unsigned char* g = static_cast<const unsigned char*>(values);
        c.sample_sizes.push_back(static_cast<std::size_t>(bytes));
        c.buf.insert(c.buf.end(), g, g + bytes);
        c.n_values += n;
        c.n_rows += 1;
        flush_values(c);   // trains and writes once enough is gathered
        c.obuf.push_back(c.n_values);
        if (c.obuf.size() * 8 >= segment_bytes) flush_offsets(c);
        return;
    }
    // A segment never splits a row: flush first when this one would not fit.
    if (!c.buf.empty() && c.buf.size() + bytes > c.segment_bytes) flush_values(c);
    const unsigned char* p = static_cast<const unsigned char*>(values);
    c.buf.insert(c.buf.end(), p, p + bytes);
    c.n_values += n;
    c.n_rows += 1;
    if (c.buf.size() >= c.segment_bytes) flush_values(c);
    c.obuf.push_back(c.n_values);
    if (c.obuf.size() * 8 >= segment_bytes) flush_offsets(c);
}

std::uint64_t StoreWriter::n_rows(int column) const {
    return impl_->col(column).n_rows;
}

bool StoreWriter::close() {
    if (impl_->closed) return true;
    Impl& w = *impl_;
    for (Impl::Col& c : w.cols) {
        w.flush_values(c, true);
        if (c.ragged) w.flush_offsets(c);
    }
    // Every level's rows add up to its parent's extent.
    for (std::size_t l = 1; l < w.levels.size(); ++l) {
        const Impl::Col& e = w.cols[static_cast<std::size_t>(w.levels[l].extent)];
        for (const Impl::Col& c : w.cols) {
            if (c.level != static_cast<int>(l) || c.n_rows == e.n_values) continue;
            std::cerr << "StoreWriter: level '" << w.levels[l].name << "' has " << e.n_values
                      << " rows by its extent, column '" << c.name << "' " << c.n_rows << std::endl;
            w.closed = true;
            if (w.in_container) w.pto.abandon();
            else { w.file->close(); std::remove(w.temp.c_str()); }
            return false;
        }
    }
    std::uint64_t rows = 0;      // the root's, which a container records
    for (const Impl::Col& c : w.cols)
        if (c.level == 0) rows = std::max(rows, c.n_rows);
    Writer dir;
    dir.version = w.uses_version6 ? 6 : 5;   // the directory's layout is 5's
    // One node per level, the root first; a level is a group of its parent.
    std::function<void(int)> node = [&](int level) {
        std::uint64_t rows = 0;
        for (const Impl::Col& c : w.cols)
            if (c.level == level) rows = std::max(rows, c.n_rows);
        if (level > 0) rows = w.cols[static_cast<std::size_t>(w.levels[static_cast<std::size_t>(level)].extent)].n_values;
        dir.str(level == 0 ? std::string() : w.levels[static_cast<std::size_t>(level)].name);   // label
        dir.u64(rows);
        dir.u64(0);              // no row mask
        dir.blob(BlobRef());
        std::uint32_t n_cols = 0;
        for (const Impl::Col& c : w.cols) n_cols += c.level == level;
        dir.u32(n_cols);
        for (const Impl::Col& c : w.cols) {
            if (c.level != level) continue;
            dir.str(c.name);
            dir.u8(static_cast<std::uint8_t>(c.type));
            dir.u64(c.n_rows);
            dir.u8(static_cast<std::uint8_t>((c.ragged ? kColumnRagged : 0) | (c.extent ? kColumnExtent : 0) |
                                             ((c.zone_map || c.reference >= 0 || !c.dictionary.empty())
                                                      ? kColumnExtended : 0)));
            dir.blob(c.data);
            if (c.ragged) {
                dir.blob(c.offsets);
                dir.u32(static_cast<std::uint32_t>(c.row_starts.size()));
                for (std::uint64_t v : c.row_starts) dir.u64(v);
            }
            dir.u64(0);          // no validity mask
            dir.blob(BlobRef());
            const std::vector<unsigned char> meta =
                    c.meta.empty() ? std::vector<unsigned char>() : metadata_to_msgpack(c.meta);
            dir.u32(static_cast<std::uint32_t>(meta.size()));
            if (!meta.empty()) dir.raw(meta.data(), meta.size());
            if (c.zone_map || c.reference >= 0 || !c.dictionary.empty())
                dir.u32((c.zone_map ? 1u : 0u) + (c.reference >= 0 ? 1u : 0u) + (c.dictionary.empty() ? 0u : 1u));
            if (!c.dictionary.empty()) {
                dir.u32(kExtensionDictionary);
                dir.u32(0);   // not ignorable: the segments need it
                dir.u64(c.dictionary.size());
                dir.raw(c.dictionary.data(), c.dictionary.size());
            }
            if (c.reference >= 0) {
                std::string path;   // the referenced column's full path
                const Impl::Col& r = w.cols[static_cast<std::size_t>(c.reference)];
                for (int l = r.level; l > 0; l = w.levels[static_cast<std::size_t>(l)].parent)
                    path = w.levels[static_cast<std::size_t>(l)].name + "/" + path;
                path += r.name;
                dir.u32(kExtensionReference);
                dir.u32(0);   // not ignorable: without it the rows are unreadable
                // script version 2: bit 7 of the first byte; then whether the
                // literals are Huffman-coded, and their code lengths
                dir.u64(2 + (c.lit.huffman ? 256 : 0) + path.size());
                const unsigned char head[2] = {static_cast<unsigned char>(c.lit.w | 0x80u),
                                               static_cast<unsigned char>(c.lit.huffman ? 1 : 0)};
                dir.raw(head, 2);
                if (c.lit.huffman) dir.raw(c.lit.len, 256);
                dir.raw(reinterpret_cast<const unsigned char*>(path.data()), path.size());
            }
            if (c.zone_map) {
                dir.u32(kExtensionZoneMap);
                dir.u32(kExtensionIgnorable);
                dir.u64(c.zone.size() * sizeof(ZoneBounds));
                if (!c.zone.empty()) dir.raw(reinterpret_cast<const unsigned char*>(c.zone.data()),
                                              c.zone.size() * sizeof(ZoneBounds));
            }
        }
        std::uint32_t n_groups = 0;
        for (const Impl::Level& l : w.levels) n_groups += l.parent == level;
        dir.u32(n_groups);
        for (std::size_t l = 1; l < w.levels.size(); ++l) {
            if (w.levels[l].parent != level) continue;
            dir.str(w.levels[l].name);
            node(static_cast<int>(l));
        }
    };
    node(0);

    BlobStream& out = *w.out;
    out.pad_to_8();
    const std::uint64_t dir_offset = out.pos;
    out.bytes(dir.b.data(), dir.b.size());
    const std::uint64_t file_bytes = out.pos;
    unsigned char head[kHeaderBytes];
    std::memset(head, 0, kHeaderBytes);
    const std::uint32_t version = w.uses_version6 ? 6 : 5;
    const std::uint32_t flags = host_is_little_endian() ? kFlagLittleEndian : 0;
    const std::uint64_t dir_bytes = dir.b.size();
    const std::uint32_t checksum = fnv1a(dir.b.data(), dir.b.size());
    std::memcpy(head, kStoreMagic, kMagicBytes);
    std::memcpy(head + 8, &version, 4);
    std::memcpy(head + 12, &flags, 4);
    std::memcpy(head + 16, &dir_offset, 8);
    std::memcpy(head + 24, &dir_bytes, 8);
    std::memcpy(head + 32, &file_bytes, 8);
    std::memcpy(head + 40, &checksum, 4);
    bool ok = out.ok;
    if (ok && (fseek64(out.h, static_cast<std::int64_t>(out.base), SEEK_SET) != 0 ||
               std::fwrite(head, 1, kHeaderBytes, out.h) != kHeaderBytes))
        ok = false;
    w.closed = true;
    if (w.in_container) {
        if (ok && std::fflush(out.h) != 0) ok = false;
        w.uid = w.pto.finish(ok ? file_bytes : 0, rows, 0);
        if (w.uid == 0) std::cerr << "StoreWriter: could not write " << w.filename << std::endl;
        return w.uid != 0;
    }
    if (!w.file->close()) ok = false;
    if (ok && !detail::replace_file(w.temp, w.filename)) ok = false;
    if (!ok) {
        std::remove(w.temp.c_str());
        std::cerr << "StoreWriter: could not write " << w.filename << std::endl;
    }
    return ok;
}

// ===========================================================================
// StoreReader -- open once, parse once, serve from a map
// ===========================================================================

struct StoreReader::Impl {
    struct Col {
        ColumnInfo info;
        BlobRef data, offsets;
        std::size_t width = 1;
        std::string meta;
        std::vector<std::uint64_t> row_starts;
        std::vector<ZoneBounds> zone;       // per data segment, when recorded
        std::string reference;              // rows are scripts against this column's
        LiteralCode lit;
        unsigned script_version = 1;
        std::vector<unsigned char> dictionary;
    };
    std::string filename;
    std::uint32_t version = 0;
    const unsigned char* map = nullptr;      // the store's first byte
    std::uint64_t size = 0;                  // the store's bytes
    const unsigned char* mapped = nullptr;   // what was mapped: the file from 0
    std::uint64_t mapped_bytes = 0;
#ifdef _WIN32
    HANDLE file = INVALID_HANDLE_VALUE;
    HANDLE mapping = nullptr;
#else
    int fd = -1;
#endif
    std::map<std::string, Col> cols;
    std::vector<std::string> order;
    std::vector<std::string> levels;   // child levels by path; each is an extent column too
    const std::uint64_t id;            // of this reader, never given again (an address is)

    Impl() : id(next_id()) {}
    ~Impl() { unmap(); }
    Impl(const Impl&) = delete;
    Impl& operator=(const Impl&) = delete;
    static std::uint64_t next_id() {
        static std::atomic<std::uint64_t> last{0};
        return ++last;
    }

    Blobs blobs() const {
        Blobs b;
        b.f = nullptr;
        b.file_bytes = size;
        b.base = 0;
        b.mem = map;
        return b;
    }
    const Col& col(const std::string& name) const {
        const auto it = cols.find(name);
        if (it == cols.end()) throw std::runtime_error(filename + ": no column '" + name + "'");
        return it->second;
    }
    static bool part_raw(const BlobSegment& s) { return s.codec == kCodecNone && s.transform == 0; }
    /// Decoded bytes [off, off + n) in place, or null.
    const void* in_place(const BlobRef& r, std::uint64_t off, std::uint64_t n) const {
        if (n == 0 || r.raw_bytes == 0) return nullptr;
        if (off > r.raw_bytes || n > r.raw_bytes - off) return nullptr;
        const std::size_t k = r.part_of(off);
        const BlobSegment s = r.part(k);
        const std::uint64_t in_part = off - r.part_start(k);
        if (!part_raw(s) || n > s.raw_bytes - in_part) return nullptr;
        if (s.offset > size || s.bytes > size - s.offset) return nullptr;
        return map + s.offset + in_part;
    }
    /// Where a ragged row's values lie: [first, second), inside the column.
    std::pair<std::uint64_t, std::uint64_t> row_values(const Col& c, std::uint64_t row) const {
        if (!c.info.ragged) throw std::runtime_error(filename + ": '" + c.info.name + "' is not ragged");
        if (row >= c.info.n_rows)
            throw std::runtime_error(filename + ": '" + c.info.name + "' has no row " + std::to_string(row));
        std::uint64_t o[2];
        blobs().read_range(c.offsets, row * 8, 16, o);
        if (o[0] > o[1] || o[1] > c.info.n_values)
            throw std::runtime_error(filename + ": '" + c.info.name + "' has damaged offsets");
        return std::make_pair(o[0], o[1]);
    }
    /// A referencing column's script for a row.
    std::vector<unsigned char> script(const Col& c, std::uint64_t row) const {
        const std::pair<std::uint64_t, std::uint64_t> at = row_values(c, row);
        std::vector<unsigned char> out(static_cast<std::size_t>(at.second - at.first));
        if (!out.empty()) blobs().read_range(c.data, at.first, at.second - at.first, out.data());
        return out;
    }
    void row(const StoreReader& self, const std::string& name, std::uint64_t row,
             std::vector<unsigned char>& out, unsigned chain) const;
    void unmap() {
#ifdef _WIN32
        if (mapped) UnmapViewOfFile(mapped);
        if (mapping) CloseHandle(mapping);
        if (file != INVALID_HANDLE_VALUE) CloseHandle(file);
        mapping = nullptr; file = INVALID_HANDLE_VALUE;
#else
        if (mapped) munmap(const_cast<unsigned char*>(mapped), static_cast<std::size_t>(mapped_bytes));
        if (fd >= 0) ::close(fd);
        fd = -1;
#endif
        map = mapped = nullptr;
    }
    void open(const std::string& name, std::uint64_t base, std::uint64_t region);
};

StoreReader::StoreReader(const std::string& filename) : impl_(new Impl) {
    impl_->open(filename, 0, 0);
}

StoreReader::StoreReader(const std::string& filename, std::uint64_t offset, std::uint64_t size)
        : impl_(new Impl) {
    if (size == 0) throw std::runtime_error(filename + ": an empty region holds no store");
    impl_->open(filename, offset, size);
}

StoreReader::StoreReader(const File& container, std::uint64_t uid) : impl_(new Impl) {
    const PtoObject o = pto_store_region(container, uid);
    if (o.uid == 0 || o.size == 0)
        throw std::runtime_error(container.filename() + ": no store object " + std::to_string(uid));
    impl_->open(container.filename(), o.offset, o.size);
}

void StoreReader::Impl::open(const std::string& name, std::uint64_t base, std::uint64_t region) {
    Impl& r = *this;
    r.filename = name;
    const std::string& filename = name;
    // The header and directory checks of every other reader, once.
    OpenStore store(filename, base, region);
    r.version = store.format_version;
    r.size = store.file_bytes;
    // A store inside a container is mapped with the file from 0 (a mapping
    // starts on a page) and served from its own first byte.
    r.mapped_bytes = base + r.size;
#ifdef _WIN32
    // FILE_SHARE_READ | FILE_SHARE_WRITE: a mapping must not veto writers.
    // The format is append-only with a generation flip; POSIX readers and
    // writers coexist on the same file, and every other Windows open here
    // (_wfsopen _SH_DENYNO, _wsopen_s _SH_DENYNO) already shares writes.
    // FILE_SHARE_READ alone made add_embedding_prefilter's _O_RDWR open
    // fail with ERROR_SHARING_VIOLATION while a read-only mapping of the
    // same database was alive.
    r.file = CreateFileW(detail::utf8_to_wide(filename).c_str(), GENERIC_READ,
                         FILE_SHARE_READ | FILE_SHARE_WRITE,
                         nullptr, OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL, nullptr);
    if (r.file == INVALID_HANDLE_VALUE) throw std::runtime_error("cannot open " + filename);
    r.mapping = CreateFileMappingW(r.file, nullptr, PAGE_READONLY, 0, 0, nullptr);
    if (r.mapping == nullptr) { r.unmap(); throw std::runtime_error("cannot map " + filename); }
    r.mapped = static_cast<const unsigned char*>(MapViewOfFile(r.mapping, FILE_MAP_READ, 0, 0,
                                                                static_cast<SIZE_T>(r.mapped_bytes)));
    if (r.mapped == nullptr) { r.unmap(); throw std::runtime_error("cannot map " + filename); }
#else
    r.fd = ::open(filename.c_str(), O_RDONLY);
    if (r.fd < 0) throw std::runtime_error("cannot open " + filename);
    void* m = mmap(nullptr, static_cast<std::size_t>(r.mapped_bytes), PROT_READ, MAP_SHARED, r.fd, 0);
    if (m == MAP_FAILED) { r.unmap(); throw std::runtime_error("cannot map " + filename); }
    r.mapped = static_cast<const unsigned char*>(m);
#endif
    r.map = r.mapped + base;
    Reader dir{store.directory.data(), store.directory.size(), 0, store.format_version};
    // A node per level: the root, then groups, named "level/column" below it.
    std::function<void(const std::string&)> node = [&](const std::string& prefix) {
        const GroupLevel level(dir);
        dir.str();                       // label
        dir.u64();                       // rows
        dir.u64(); dir.blob();           // row mask
        const std::uint32_t n_columns = dir.u32();
        for (std::uint32_t k = 0; k < n_columns; ++k) {
            Impl::Col c;
            const std::string own = dir.str();
            c.info.name = prefix.empty() ? own : prefix + "/" + own;
            const std::uint8_t raw_type = dir.u8();
            c.info.n_rows = dir.u64();
            const std::uint8_t flags = dir.u8();
            c.data = dir.blob();
            if (flags & kColumnRagged) {
                c.offsets = dir.blob();
                c.row_starts = read_row_starts(dir);
            }
            dir.u64(); dir.blob();       // mask
            if (dir.version >= 2) {
                const std::string stored = dir.str();
                c.meta = dir.version >= 3
                        ? metadata_from_msgpack(reinterpret_cast<const unsigned char*>(stored.data()), stored.size())
                        : stored;
            }
            if (!known_column_type(raw_type))
                throw std::runtime_error(filename + ": unknown column type for '" + c.info.name + "'");
            c.info.type = static_cast<ColumnType>(raw_type);
            if (c.info.type == ColumnType::String) dir.blob();
            for (const ColumnExtension& e : read_extensions(dir, flags)) {
                if (e.tag == kExtensionZoneMap) {
                    c.zone.resize(e.bytes.size() / 16);
                    if (!c.zone.empty()) std::memcpy(c.zone.data(), e.bytes.data(), c.zone.size() * 16);
                } else if (e.tag == kExtensionDictionary) {
                    c.dictionary.assign(e.bytes.begin(), e.bytes.end());
                } else if (e.tag == kExtensionReference && !e.bytes.empty()) {
                    const unsigned char first = static_cast<unsigned char>(e.bytes[0]);
                    std::size_t at = 1;
                    c.lit.w = first & 0x7Fu;
                    if (first & 0x80u) {   // script version 2
                        c.script_version = 2;
                        if (e.bytes.size() < 2) throw std::runtime_error(filename + ": invalid reference");
                        const bool huffman = e.bytes[1] != 0;
                        at = 2;
                        if (huffman) {
                            if (e.bytes.size() < 2 + 256) throw std::runtime_error(filename + ": invalid reference");
                            c.lit.set_lengths(reinterpret_cast<const unsigned char*>(e.bytes.data() + 2));
                            at += 256;
                        }
                    }
                    c.reference = e.bytes.substr(at);
                    c.info.reference = c.reference;
                    if (c.lit.w == 0 || c.lit.w > 8)
                        throw std::runtime_error(filename + ": '" + c.info.name + "': invalid reference");
                } else if (!(e.flags & kExtensionIgnorable)) {
                    throw std::runtime_error(filename + ": '" + c.info.name +
                                             "' needs a newer reader (extension " +
                                             std::to_string(e.tag) + ")");
                }
            }
            blobs().inside(c.data);
            blobs().inside(c.offsets);
            c.info.ragged = (flags & kColumnRagged) != 0;
            c.info.extent = (flags & kColumnExtent) != 0;
            c.width = std::max<std::size_t>(element_bytes(c.info.type), 1);
            c.info.n_segments = c.data.raw_bytes == 0 ? 0 : c.data.n_parts();
            c.info.stored_bytes = c.data.bytes;
            c.info.raw_bytes = c.data.raw_bytes;
            c.info.n_values = c.info.ragged ? c.data.raw_bytes / c.width : c.info.n_rows;
            // n_rows + 1 offsets; a column that never got a row may have none.
            if (c.info.ragged && c.info.n_rows >= c.offsets.raw_bytes / 8 &&
                !(c.info.n_rows == 0 && c.offsets.raw_bytes == 0))
                throw std::runtime_error(filename + ": '" + c.info.name + "' has fewer offsets than rows");
            for (std::size_t j = 0; j < c.row_starts.size(); ++j)
                if (c.row_starts[j] > (j + 1 < c.row_starts.size() ? c.row_starts[j + 1] : c.info.n_rows))
                    throw std::runtime_error(filename + ": '" + c.info.name + "' has a damaged row index");
            if (c.info.extent) {
                // its values are the child level's rows, which it does not store
                std::uint64_t last = 0;
                if (c.info.n_rows > 0 || c.offsets.raw_bytes >= 8)
                    blobs().read_range(c.offsets, c.info.n_rows * 8, 8, &last);
                c.info.n_values = last;
                r.levels.push_back(c.info.name);
            }
            r.order.push_back(c.info.name);
            Impl::Col& placed = r.cols[c.info.name] = c;
            if (!placed.dictionary.empty()) placed.data.dictionary = &placed.dictionary;
        }
        const std::uint32_t n_groups = dir.u32();
        for (std::uint32_t g = 0; g < n_groups; ++g) {
            const std::string name = dir.str();
            node(prefix.empty() ? name : prefix + "/" + name);
        }
    };
    node(std::string());
}

StoreReader::~StoreReader() = default;

std::vector<std::string> StoreReader::levels() const { return impl_->levels; }

std::vector<std::pair<double, double>> StoreReader::zone_map(const std::string& name) const {
    const Impl::Col& c = impl_->col(name);
    std::vector<std::pair<double, double>> out;
    for (const ZoneBounds& z : c.zone) out.push_back(std::make_pair(z.lo, z.hi));
    return out;
}

std::vector<std::size_t> StoreReader::segments_where(const std::string& name, double lo,
                                                     double hi) const {
    const Impl::Col& c = impl_->col(name);
    std::vector<std::size_t> out;
    if (c.zone.size() != c.info.n_segments) {
        // no zone map: every segment might hold such a value
        for (std::size_t k = 0; k < c.info.n_segments; ++k) out.push_back(k);
        return out;
    }
    for (std::size_t k = 0; k < c.zone.size(); ++k)
        if (c.zone[k].hi >= lo && c.zone[k].lo <= hi) out.push_back(k);
    return out;
}

std::pair<std::uint64_t, std::uint64_t> StoreReader::extent(const std::string& level,
                                                            std::uint64_t parent_row) const {
    const Impl::Col& c = impl_->col(level);
    if (!c.info.extent) throw std::runtime_error(impl_->filename + ": '" + level + "' is not a level");
    std::uint64_t o[2];
    offsets(level, parent_row, 1, o);
    return std::make_pair(o[0], o[1]);
}

std::uint64_t StoreReader::parent(const std::string& level, std::uint64_t row) const {
    const Impl::Col& c = impl_->col(level);
    if (!c.info.extent) throw std::runtime_error(impl_->filename + ": '" + level + "' is not a level");
    if (row >= c.info.n_values)
        throw std::runtime_error(impl_->filename + ": '" + level + "' has no row " + std::to_string(row));
    // the last parent row whose first child is at or before `row`
    std::uint64_t lo = 0, hi = c.info.n_rows;   // answer in [lo, hi)
    while (hi - lo > 1) {
        const std::uint64_t mid = lo + (hi - lo) / 2;
        std::uint64_t first = 0;
        offsets(level, mid, 0, &first);
        if (first <= row) lo = mid; else hi = mid;
    }
    return lo;
}

std::uint32_t StoreReader::format_version() const { return impl_->version; }
std::vector<std::string> StoreReader::columns() const { return impl_->order; }
bool StoreReader::has_column(const std::string& name) const { return impl_->cols.count(name) != 0; }
ColumnInfo StoreReader::info(const std::string& name) const { return impl_->col(name).info; }
std::string StoreReader::metadata(const std::string& name) const { return impl_->col(name).meta; }

void StoreReader::read(const std::string& name, std::uint64_t first, std::uint64_t n,
                       void* out) const {
    const Impl::Col& c = impl_->col(name);
    if (c.info.type == ColumnType::Bool || c.info.type == ColumnType::String)
        throw std::runtime_error(impl_->filename + ": '" + name + "' is not a plain array");
    if (first > c.info.n_values || n > c.info.n_values - first)
        throw std::runtime_error(impl_->filename + ": '" + name + "' has no values " +
                                 std::to_string(first) + "+" + std::to_string(n));
    impl_->blobs().read_range(c.data, first * c.width, n * c.width, out);
}

const void* StoreReader::view(const std::string& name, std::uint64_t first, std::uint64_t n) const {
    const Impl::Col& c = impl_->col(name);
    if (first > c.info.n_values || n > c.info.n_values - first) return nullptr;
    return impl_->in_place(c.data, first * c.width, n * c.width);
}

void StoreReader::offsets(const std::string& name, std::uint64_t first, std::uint64_t n,
                          std::uint64_t* out) const {
    const Impl::Col& c = impl_->col(name);
    if (!c.info.ragged) throw std::runtime_error(impl_->filename + ": '" + name + "' is not ragged");
    if (first > c.info.n_rows || n > c.info.n_rows - first)
        throw std::runtime_error(impl_->filename + ": '" + name + "' has no rows there");
    impl_->blobs().read_range(c.offsets, first * 8, (n + 1) * 8, out);
}

std::uint64_t StoreReader::row_size(const std::string& name, std::uint64_t row) const {
    const Impl::Col& c = impl_->col(name);
    if (c.reference.empty()) {
        const std::pair<std::uint64_t, std::uint64_t> at = impl_->row_values(c, row);
        return at.second - at.first;
    }
    // the row's length leads its script
    const std::vector<unsigned char> script = impl_->script(c, row);
    BitReader in{script.data(), script.size(), 0};
    read_script_head(in, c.script_version);
    return in.gamma() - 1;
}

void StoreReader::row(const std::string& name, std::uint64_t row,
                      std::vector<unsigned char>& out) const {
    impl_->row(*this, name, row, out, 0);
}

void StoreReader::Impl::row(const StoreReader& self, const std::string& name, std::uint64_t row,
                            std::vector<unsigned char>& out, unsigned chain) const {
    const Col& c = col(name);
    if (c.info.extent) throw std::runtime_error(filename + ": '" + name + "' is a level; read its extent");
    if (c.reference.empty()) {
        const std::pair<std::uint64_t, std::uint64_t> at = row_values(c, row);
        const std::uint64_t n = (at.second - at.first) * c.width;
        out.resize(static_cast<std::size_t>(n));
        if (n != 0) blobs().read_range(c.data, at.first * c.width, n, out.data());
        return;
    }
    if (chain > kMaxReferenceChain)
        throw std::runtime_error(filename + ": '" + name + "' refers to itself without end");
    // A small per-thread cache of decoded rows: a run of siblings read in
    // order then decodes each row once.
    struct Cached { std::uint64_t reader; std::string column; std::uint64_t row; std::vector<unsigned char> v; };
    thread_local std::vector<Cached> cache;
    for (const Cached& k : cache)
        if (k.reader == id && k.row == row && k.column == name) { out = k.v; return; }
    const std::vector<unsigned char> stored = script(c, row);
    BitReader in{stored.data(), stored.size(), 0};
    const ScriptHead head = read_script_head(in, c.script_version);
    std::vector<unsigned char> ref;
    if (head.mode == 1) {
        const std::string::size_type slash = name.find_last_of('/');
        const std::string level = slash == std::string::npos ? std::string() : name.substr(0, slash);
        const std::uint64_t parent = self.parent(level, row);
        if (head.sibling) {
            const std::uint64_t first = self.extent(level, parent).first;
            if (first > row || head.sibling > row - first)
                throw std::runtime_error(filename + ": '" + name + "': a sibling outside its parent");
            this->row(self, name, row - head.sibling, ref, chain + 1);
        } else {
            this->row(self, c.reference, parent, ref, chain + 1);
        }
    }
    apply_script(in, head, ref.data(), ref.size(), c.lit, out);
    if (cache.size() >= 16) cache.erase(cache.begin());
    cache.push_back(Cached{id, name, row, out});
}

const void* StoreReader::row_view(const std::string& name, std::uint64_t row,
                                  std::uint64_t* n) const {
    if (impl_->col(name).info.extent)
        throw std::runtime_error(impl_->filename + ": '" + name + "' is a level; read its extent");
    if (!impl_->col(name).reference.empty()) {   // decoded, never in place
        if (n) *n = row_size(name, row);
        return nullptr;
    }
    const Impl::Col& c = impl_->col(name);
    const std::pair<std::uint64_t, std::uint64_t> at = impl_->row_values(c, row);
    if (n) *n = at.second - at.first;
    if (at.first == at.second) return impl_->map;   // an empty row: any valid pointer
    return impl_->in_place(c.data, at.first * c.width, (at.second - at.first) * c.width);
}

std::size_t StoreReader::n_segments(const std::string& name) const {
    return impl_->col(name).info.n_segments;
}

SegmentInfo StoreReader::segment(const std::string& name, std::size_t k) const {
    const Impl::Col& c = impl_->col(name);
    if (k >= c.info.n_segments) throw std::runtime_error(impl_->filename + ": no segment there");
    const BlobSegment s = c.data.part(k);
    SegmentInfo out;
    out.first_value = c.data.part_start(k) / c.width;
    out.n_values = s.raw_bytes / c.width;
    out.raw = Impl::part_raw(s);
    if (!c.info.ragged) {
        out.first_row = out.first_value;
        out.n_rows = out.n_values;
        return out;
    }
    // The directory holds each segment's first row; a segment never splits a row.
    if (c.row_starts.size() != c.info.n_segments)
        throw std::runtime_error(impl_->filename + ": '" + name + "' has no row index");
    out.first_row = c.row_starts[k];
    const std::uint64_t next = k + 1 < c.row_starts.size() ? c.row_starts[k + 1] : c.info.n_rows;
    out.n_rows = next - out.first_row;
    return out;
}

const void* StoreReader::segment_data(const std::string& name, std::size_t k,
                                      std::vector<unsigned char>& scratch) const {
    const Impl::Col& c = impl_->col(name);
    if (k >= c.info.n_segments) throw std::runtime_error(impl_->filename + ": no segment there");
    const BlobSegment s = c.data.part(k);
    if (Impl::part_raw(s)) {
        if (s.offset > impl_->size || s.bytes > impl_->size - s.offset)
            throw std::runtime_error(impl_->filename + ": a segment points past the end");
        return impl_->map + s.offset;
    }
    BlobRef one;
    one.dictionary = c.data.dictionary;
    one.offset = s.offset; one.bytes = s.bytes; one.codec = s.codec;
    one.transform = s.transform; one.raw_bytes = s.raw_bytes;
    scratch.resize(static_cast<std::size_t>(s.raw_bytes));
    impl_->blobs().read_part(one, 0, s.raw_bytes, scratch.data());
    return scratch.data();
}

void StoreReader::advise_sequential(const std::string& name) const {
#ifndef _WIN32
    const Impl::Col& c = impl_->col(name);
    const std::size_t page = static_cast<std::size_t>(sysconf(_SC_PAGESIZE));
    // Offsets in the file, not the store: a mapping advises on whole pages.
    const std::uint64_t base = static_cast<std::uint64_t>(impl_->map - impl_->mapped);
    for (std::size_t k = 0; k < c.info.n_segments; ++k) {
        const BlobSegment s = c.data.part(k);
        const std::uint64_t begin = (base + s.offset) / page * page;
        const std::uint64_t end = std::min<std::uint64_t>(base + s.offset + s.bytes,
                                                          impl_->mapped_bytes);
        if (end > begin)
            madvise(const_cast<unsigned char*>(impl_->mapped) + begin,
                    static_cast<std::size_t>(end - begin), MADV_SEQUENTIAL);
    }
#else
    (void)name;
#endif
}

DataStore read_store(const std::string& filename) {
    DataStore out;
    read_store_into(out, filename);
    return out;
}

bool is_store_file(const std::string& filename) {
    // Quiet: this asks whether a path is a store, and "it is not" -- including
    // "there is nothing there" -- is the answer, not a failure to report.
    StoreHandle f(filename.c_str(), "rb", false);
    if (!f.ok()) return false;
    char magic[kMagicBytes];
    return std::fread(magic, 1, kMagicBytes, f.get()) == kMagicBytes &&
           std::memcmp(magic, kStoreMagic, kMagicBytes) == 0;
}

std::vector<std::string> store_columns(const std::string& filename,
                                       std::uint64_t base, std::uint64_t bytes,
                                       const std::string& group) {
    std::vector<std::string> columns;
    try {
        OpenStore file(filename, base, bytes);
        Reader dir{file.directory.data(), file.directory.size(), 0, file.format_version};
        std::vector<std::string> paths;
        walk_paths(dir, std::string(), paths, &columns, group, group.empty());
    } catch (const std::exception&) {
        return {};
    }
    return columns;
}

std::vector<std::string> store_columns(const std::string& filename,
                                       const std::string& group) {
    return store_columns(filename, 0, 0, group);
}

std::vector<std::string> store_groups(const std::string& filename,
                                      std::uint64_t base, std::uint64_t bytes) {
    std::vector<std::string> paths;
    try {
        OpenStore file(filename, base, bytes);
        Reader dir{file.directory.data(), file.directory.size(), 0, file.format_version};
        walk_paths(dir, std::string(), paths, nullptr, std::string(), false);
    } catch (const std::exception&) {
        return {};
    }
    return paths;
}

std::vector<std::string> store_groups(const std::string& filename) {
    return store_groups(filename, 0, 0);
}

}  // namespace pto

// ===========================================================================
// PTO implementation
// ===========================================================================
namespace pto {


namespace {

// --- object names as paths --------------------------------------------------
//
// An object name doubles as a relative path: File::disassemble puts the
// container back as a directory tree and the name carries the layout. That
// makes a name an instruction to write somewhere, so it has to be one that
// cannot point outside the directory it is given -- a container is an
// interchange format, and disassemble is what a recipient runs on a file
// somebody else wrote.
//
// Checked on the way in (emit_object) and again on the way out (disassemble).
// Both, because the two guard different things: the writer keeps this
// library from producing a container nobody can safely unpack, and the reader
// is what actually stands between a hostile file and the filesystem. Neither
// alone is enough.
//
// Rejected rather than sanitised. Rewriting "../x" to "x" would put the object
// somewhere the container did not ask for, silently, and a caller cannot
// predict where its data landed; refusing names the file and the object.

/*!
 * \brief Is `raw` usable as a relative path under a target directory?
 *
 * \param raw  the object name
 * \param why  set to the reason when the answer is false
 *
 * Both separators are considered whatever the host is: a container written on
 * one platform is disassembled on another, and `\` is an ordinary filename
 * character on POSIX but a separator on Windows. A name that traverses only on
 * Windows must still be refused on Linux, or the check is a no-op exactly where
 * the file crosses machines.
 */
bool name_is_a_safe_relative_path(const std::string& raw, std::string* why) {
    if (raw.empty()) { *why = "is empty"; return false; }

    std::string s = raw;
    for (std::size_t i = 0; i < s.size(); i++) if (s[i] == '\\') s[i] = '/';

    if (s[0] == '/') { *why = "is an absolute path"; return false; }
    // A drive-relative or drive-absolute name ("C:x", "C:\x"), and with the
    // backslashes already folded, a UNC prefix arrives as a leading "//".
    if (s.size() >= 2 && s[1] == ':' &&
        ((s[0] >= 'A' && s[0] <= 'Z') || (s[0] >= 'a' && s[0] <= 'z'))) {
        *why = "names a drive"; return false;
    }

    // Walk the components keeping the depth below the target. "a/../b" is fine
    // -- it normalises to "b" and stays inside. What escapes is a ".." that
    // takes the depth negative, so that is what is refused.
    int depth = 0;
    std::size_t i = 0;
    while (i <= s.size()) {
        std::size_t j = s.find('/', i);
        if (j == std::string::npos) j = s.size();
        const std::string part = s.substr(i, j - i);
        if (part == "..") {
            if (--depth < 0) {
                *why = "walks out of the directory with '..'";
                return false;
            }
        } else if (!part.empty() && part != ".") {
            ++depth;
        }
        if (j == s.size()) break;
        i = j + 1;
    }
    if (depth == 0) { *why = "names no file once it is normalised"; return false; }
    return true;
}

/*!
 * \brief The writers' shared refusal: empty when `name` may be written.
 *
 * There is more than one place that lays down an object header -- `emit_object`
 * and `pto_add_store`, which does not go through it -- so the check and its
 * wording live here rather than at each, where they would drift.
 *
 * An empty name is allowed: `disassemble` falls back to the uid for one.
 */
std::string why_name_cannot_be_written(const std::string& name) {
    if (name.empty()) return std::string();
    std::string why;
    if (name_is_a_safe_relative_path(name, &why)) return std::string();
    return "the object name \"" + name + "\" " + why +
           "; a name is used as a relative path when the container is "
           "disassembled, so it has to stay under the target directory";
}

// --- element ids ------------------------------------------------------------
//
// Borrowed from Matroska wherever Matroska already means what PTO needs, with
// Matroska's own ids, so a generic EBML parser walks a .pto file and prints
// most of it with the right names. Only what is genuinely new gets a new id,
// and those live in 0x1E54xx, where Matroska assigns nothing.

const std::uint32_t kEBML            = 0x1A45DFA3;
const std::uint32_t kEBMLVersion     = 0x4286;
const std::uint32_t kEBMLReadVersion = 0x42F7;
const std::uint32_t kEBMLMaxIDLength = 0x42F2;
const std::uint32_t kEBMLMaxSizeLen  = 0x42F3;
const std::uint32_t kDocType         = 0x4282;
const std::uint32_t kDocTypeVersion  = 0x4287;
const std::uint32_t kDocTypeReadVer  = 0x4285;

const std::uint32_t kSegment      = 0x18538067;
const std::uint32_t kSeekHead     = 0x114D9B74;
const std::uint32_t kSeek         = 0x4DBB;
const std::uint32_t kSeekID       = 0x53AB;
const std::uint32_t kSeekPosition = 0x53AC;
const std::uint32_t kInfo         = 0x1549A966;
const std::uint32_t kSegmentUUID  = 0x73A4;
const std::uint32_t kTitle        = 0x7BA9;
const std::uint32_t kMuxingApp    = 0x4D80;
const std::uint32_t kWritingApp   = 0x5741;
const std::uint32_t kDateUTC      = 0x4461;
const std::uint32_t kAttachments  = 0x1941A469;
const std::uint32_t kAttachedFile = 0x61A7;
const std::uint32_t kFileDescr    = 0x467E;
const std::uint32_t kFileName     = 0x466E;
const std::uint32_t kFileMedia    = 0x4660;
const std::uint32_t kFileData     = 0x465C;
const std::uint32_t kFileUID      = 0x46AE;
/// FileUID is rewritten in place when an object moves, so it is always
/// written in eight octets: a narrower replacement would shorten the
/// element and shift every sibling after it.
const int kUidOctets = 8;
const std::uint32_t kTags         = 0x1254C367;
const std::uint32_t kTag          = 0x7373;
const std::uint32_t kTargets      = 0x63C0;
const std::uint32_t kTagAttachUID = 0x63C6;
const std::uint32_t kSimpleTag    = 0x67C8;
const std::uint32_t kTagName      = 0x45A3;
const std::uint32_t kTagString    = 0x4487;
const std::uint32_t kTagBinary    = 0x4485;
const std::uint32_t kVoid         = 0xEC;
const std::uint32_t kCRC32        = 0xBF;
const std::uint32_t kCues         = 0x1C53BB6B;
const std::uint32_t kCuePoint     = 0xBB;

const std::uint32_t kPtoKind        = 0x1E54F001;
const std::uint32_t kPtoEncoding    = 0x1E54F002;
const std::uint32_t kPtoRowCount    = 0x1E54F003;
const std::uint32_t kPtoRawSize     = 0x1E54F004;   ///< decoded size of a coded payload
const std::uint32_t kPtoGeneration  = 0x1E54F010;
const std::uint32_t kPtoSeekUID     = 0x1E54F011;
const std::uint32_t kPtoTagIndex    = 0x1E54F020;
const std::uint32_t kPtoTagSrcType  = 0x1E54F021;
const std::uint32_t kPtoTagUInt     = 0x1E54F022;
const std::uint32_t kPtoTagInt      = 0x1E54F023;
const std::uint32_t kPtoTagFloat    = 0x1E54F024;
const std::uint32_t kPtoTagDate     = 0x1E54F025;
const std::uint32_t kPtoTagUID      = 0x1E54F026;
const std::uint32_t kPtoTagUIDs     = 0x1E54F027;
const std::uint32_t kPtoTagFloats   = 0x1E54F028;
const std::uint32_t kPtoTagInts     = 0x1E54F029;
const std::uint32_t kPtoCueUID      = 0x1E54F030;
const std::uint32_t kPtoCueEvent    = 0x1E54F031;
const std::uint32_t kPtoCueOffset   = 0x1E54F032;
const std::uint32_t kPtoCueTime     = 0x1E54F033;
const std::uint32_t kPtoAnnotations = 0x1E54F100;
const std::uint32_t kPtoAnnotation  = 0x1E54F101;
const std::uint32_t kPtoAnnTarget   = 0x1E54F102;
const std::uint32_t kPtoAnnFirstRow = 0x1E54F103;
const std::uint32_t kPtoAnnLastRow  = 0x1E54F104;
const std::uint32_t kPtoAnnText     = 0x1E54F105;
const std::uint32_t kPtoAnnAuthor   = 0x1E54F106;
const std::uint32_t kPtoAnnDate     = 0x1E54F107;
const std::uint32_t kPtoBanner      = 0x1E54F040;

/// Every size that may have to grow later is written this wide from the start.
/// RFC 8794 permits an over-wide Data Size expressly so it can be overwritten,
/// and that permission is what makes in-place update possible at all.
const int kWideSize = 8;

/// Payload bytes each SeekHead is given at least, so it can be rewritten where
/// it lies; \ref File::create takes more when asked for more objects.
/// The commit protocol depends on that: a SeekHead that had to move could not
/// be the fallback for the move.
const std::uint64_t kSeekHeadReserve = 8192;

/// A Void needs one octet of id and one of size, so a gap of exactly one octet
/// can hold nothing at all and must never be left.
const std::uint64_t kMinVoid = 2;

/*!
 * \brief Every payload starts on a multiple of this.
 *
 * EBML guarantees no alignment -- an element header is a variable number of
 * octets, so `FileData` would otherwise begin wherever the name and the encoding
 * strings happened to leave it. That is fine for bytes and wrong for everything
 * a payload actually is here: a PTU record stream is `uint32`, a `.dstore`
 * column is `double`, and a reader that wants to map the file and point at one
 * without copying needs the first byte on a boundary.
 *
 * Eight, not four, and it costs nothing to say eight: it satisfies the 32-bit
 * case as well, and it is the alignment `.dstore` already uses for its own
 * blobs -- those offsets are relative to the store, so the store has to start
 * 8-aligned for them to be 8-aligned in the file.
 *
 * A writer pads with `Void`, records nothing about having done so, and a reader
 * must still check rather than assume: the specification makes this a SHOULD,
 * and an alignment a conformant writer may omit is not one a reader may rely on.
 */
const std::uint64_t kPayloadAlign = 8;

/*!
 * \brief A write that stays inside one block of this size is made as a whole,
 *        also when the program is killed.
 *
 * One that goes on in the next block may end at the boundary: glibc's stdio
 * hands it to the system in two parts, and Linux may stop a single write()
 * between two pages (it does on tmpfs). So the few octets that decide how the
 * file is read -- an element's header, a Data Size -- never cross one.
 */
const std::uint64_t kWriteBlock = 4096;

/// The longest header of a Void: its ID and a Data Size of eight octets.
const std::uint64_t kVoidHeader = 9;

/// Octets from `at` to the end of its block.
std::uint64_t left_in_block(std::uint64_t at) { return kWriteBlock - at % kWriteBlock; }

/// Longer object headers may cross a block: keeping them in one costs too much.
const std::uint64_t kHeaderInBlock = 1024;

/// Bytes of padding that put `at` on a \ref kPayloadAlign boundary, never
/// leaving a gap of one octet -- which is the one size a Void cannot be.
std::uint64_t align_pad(std::uint64_t at) {
    std::uint64_t pad = (kPayloadAlign - (at % kPayloadAlign)) % kPayloadAlign;
    if (pad != 0 && pad < kMinVoid) pad += kPayloadAlign;
    return pad;
}

// --- EBML primitives --------------------------------------------------------

int id_octets(std::uint32_t id) {
    if (id <= 0xFF) return 1;
    if (id <= 0xFFFF) return 2;
    if (id <= 0xFFFFFF) return 3;
    return 4;
}

/// Octets needed to hold `v` as a Data Size. All-ones is reserved for "unknown",
/// so a value that would encode as all-ones needs one octet more.
int size_octets(std::uint64_t v) {
    for (int n = 1; n <= 8; n++)
        if (v < ((1ULL << (7 * n)) - 1)) return n;
    return 8;
}

/// Octets a value occupies as an EBML integer: the fewest that hold it.
int uint_octets(std::uint64_t v) {
    int n = 0;
    while (v != 0) { n++; v >>= 8; }
    return n == 0 ? 1 : n;
}

/*!
 * \brief Bytes of element header in front of an object's payload.
 *
 * `head_bytes` is the AttachedFile's own children -- uid, kind, encoding, name
 * -- whose length varies with the strings. Everything else here is a fixed
 * width, which is what makes the payload's landing position computable before a
 * byte is written, and therefore what makes \ref align_pad possible.
 */
std::uint64_t header_before_payload(std::size_t head_bytes) {
    return id_octets(kAttachments) + kWideSize +
           id_octets(kAttachedFile) + kWideSize +
           head_bytes + id_octets(kFileData) + kWideSize;
}

std::uint32_t crc32_ebml(const unsigned char* p, std::size_t n) {
    std::uint32_t c = 0xFFFFFFFFu;
    for (std::size_t i = 0; i < n; i++) {
        c ^= p[i];
        for (int k = 0; k < 8; k++)
            c = (c >> 1) ^ (0xEDB88320u & (0u - (c & 1u)));
    }
    return c ^ 0xFFFFFFFFu;
}

/// Builds an element tree in memory. Everything except a payload goes through
/// here; payloads are streamed straight to the file and never buffered.
struct Buf {
    std::vector<unsigned char> b;

    void raw(const void* p, std::size_t n) {
        const unsigned char* c = static_cast<const unsigned char*>(p);
        b.insert(b.end(), c, c + n);
    }
    void put_id(std::uint32_t id) {
        const int n = id_octets(id);
        for (int i = n - 1; i >= 0; i--) b.push_back((id >> (8 * i)) & 0xFF);
    }
    void put_size(std::uint64_t v, int octets = 0) {
        const int n = octets ? octets : size_octets(v);
        const std::uint64_t enc = v | (1ULL << (7 * n));
        for (int i = n - 1; i >= 0; i--) b.push_back((enc >> (8 * i)) & 0xFF);
    }
    void be(std::uint64_t v, int n) {
        for (int i = n - 1; i >= 0; i--) b.push_back((v >> (8 * i)) & 0xFF);
    }

    void uint_elem(std::uint32_t id, std::uint64_t v) {
        const int n = uint_octets(v);
        put_id(id); put_size(n); be(v, n);
    }

    /*!
     * An unsigned integer written in a fixed number of octets, so the element
     * has the same length whatever the value is.
     *
     * Needed wherever an element is **rewritten in place**. `uint_elem` packs
     * to the smallest width that holds the value, which is right for a value
     * written once; it is wrong for one that is written again later, because a
     * smaller replacement leaves the tail of the old element behind and every
     * following child is then read from the wrong offset. That is a silent
     * corruption, not a failure: the next parse simply finds an empty
     * PtoEncoding.
     */
    void uint_elem_fixed(std::uint32_t id, std::uint64_t v, int n) {
        put_id(id); put_size(n); be(v, n);
    }
    void int_elem(std::uint32_t id, long long v) {
        int n = 1;
        while (n < 8) {
            const long long lo = -(1LL << (8 * n - 1)), hi = (1LL << (8 * n - 1)) - 1;
            if (v >= lo && v <= hi) break;
            n++;
        }
        put_id(id); put_size(n); be(static_cast<std::uint64_t>(v), n);
    }
    void float_elem(std::uint32_t id, double v) {
        std::uint64_t bits;
        std::memcpy(&bits, &v, 8);
        put_id(id); put_size(8); be(bits, 8);
    }
    void text_elem(std::uint32_t id, const std::string& s) {
        put_id(id); put_size(s.size()); raw(s.data(), s.size());
    }
    void bytes_elem(std::uint32_t id, const unsigned char* p, std::size_t n) {
        put_id(id); put_size(n); raw(p, n);
    }
    void master(std::uint32_t id, const Buf& child, int size_octets_ = 0) {
        put_id(id); put_size(child.b.size(), size_octets_);
        raw(child.b.data(), child.b.size());
    }
};

/// Walks what Buf wrote. Refuses to run off the end: a truncated element is a
/// damaged file, not licence to read whatever follows.
struct Cursor {
    const unsigned char* p = nullptr;
    std::size_t n = 0, i = 0;
    /// Where the element last returned begins, relative to `p`. What lets a
    /// caller locate its Data Size without assuming a width.
    std::size_t hdr = 0;

    bool done() const { return i >= n; }

    bool element(std::uint32_t* id, const unsigned char** data, std::uint64_t* size) {
        if (i >= n) return false;
        hdr = i;
        const unsigned char first = p[i];
        if (first == 0) return false;
        int len = 1;
        while (len <= 4 && !(first & (0x80 >> (len - 1)))) len++;
        if (len > 4 || i + len > n) return false;
        std::uint32_t v = 0;
        for (int k = 0; k < len; k++) v = (v << 8) | p[i + k];
        i += len;

        if (i >= n) return false;
        const unsigned char sf = p[i];
        if (sf == 0) return false;
        int slen = 1;
        while (slen <= 8 && !(sf & (0x80 >> (slen - 1)))) slen++;
        if (slen > 8 || i + slen > n) return false;
        std::uint64_t sz = sf & (0xFF >> slen);
        for (int k = 1; k < slen; k++) sz = (sz << 8) | p[i + k];
        i += slen;
        if (sz == ((1ULL << (7 * slen)) - 1)) return false;   // unknown size
        if (i + sz > n) return false;

        *id = v; *data = p + i; *size = sz;
        i += static_cast<std::size_t>(sz);
        return true;
    }
};

std::uint64_t get_uint(const unsigned char* p, std::uint64_t n) {
    std::uint64_t v = 0;
    for (std::uint64_t i = 0; i < n && i < 8; i++) v = (v << 8) | p[i];
    return v;
}

long long get_int(const unsigned char* p, std::uint64_t n) {
    if (n == 0) return 0;
    long long v = (p[0] & 0x80) ? -1 : 0;
    for (std::uint64_t i = 0; i < n && i < 8; i++)
        v = static_cast<long long>((static_cast<std::uint64_t>(v) << 8) | p[i]);
    return v;
}

double get_float(const unsigned char* p, std::uint64_t n) {
    if (n == 8) {
        const std::uint64_t bits = get_uint(p, 8);
        double d;
        std::memcpy(&d, &bits, 8);
        return d;
    }
    if (n == 4) {
        std::uint32_t bits = static_cast<std::uint32_t>(get_uint(p, 4));
        float f;
        std::memcpy(&f, &bits, 4);
        return f;
    }
    return 0.0;
}

std::string get_text(const unsigned char* p, std::uint64_t n) {
    return std::string(reinterpret_cast<const char*>(p), static_cast<std::size_t>(n));
}

// --- the file ---------------------------------------------------------------

#ifdef _WIN32
/*!
 * \brief Where the writer lock lives: one byte far past any real end of file.
 *
 * A Windows byte-range lock is mandatory -- it stops other processes *reading*
 * the locked range, not just writing it -- so locking byte 0 would shut out the
 * readers this lock exists to leave alone. A byte nothing will ever hold data
 * at makes it a pure flag. POSIX has no equivalent problem: `flock` takes no
 * range and readers never ask for the lock.
 */
const std::uint32_t kLockOffsetLo = 0;
const std::uint32_t kLockOffsetHi = 0x7FFFFFFF;
#endif

}  // namespace   (the anonymous one; reopened just below)

// FileHandle lives in `detail`, not in the anonymous namespace, because
// File::Impl keeps one as a member. A member whose type has internal
// linkage gives the enclosing class a different type in every translation
// unit -- GCC says so as -Wsubobject-linkage -- which is exactly the kind
// of quiet one-definition-rule breach a header must not carry, however
// few translation units compile the implementation today.
namespace detail {
class FileHandle {
public:
    /// What \ref open_exclusive did about the lock.
    enum LockResult {
        kLockTaken,       ///< we hold it
        kLockBusy,        ///< someone else holds it; nothing was opened
        kLockUnsupported  ///< the filesystem has no locks; the file is open anyway
    };

    FileHandle() = default;
    ~FileHandle() { close(); }
    FileHandle(const FileHandle&) = delete;
    FileHandle& operator=(const FileHandle&) = delete;

    bool open(const std::string& path, const char* mode) {
        close();
        reading_ = std::strcmp(mode, "rb") == 0;
        // open_file, not fopen: a container may live under a path the active
        // Windows code page cannot name, and reading one must not depend on
        // what the machine is set to.
        f_ = open_file(path, mode, false);
        return f_ != nullptr;
    }

    /*!
     * \brief Open for writing, holding an exclusive advisory lock.
     *
     * The lock is taken on the descriptor before the file is truncated, so a
     * `create` against a container someone else is writing fails without having
     * destroyed it -- which is why this cannot be `fopen("w+b")` plus a lock.
     *
     * \param create make the file if it is missing, and truncate it. False
     *        opens an existing file and fails if there is none.
     * \param why set on every return; see \ref LockResult.
     */
    bool open_exclusive(const std::string& path, bool create, LockResult* why) {
        close();
        reading_ = false;
        *why = kLockTaken;
#ifdef _WIN32
        const int flags = _O_RDWR | _O_BINARY | (create ? (_O_CREAT) : 0);
        int fd = -1;
        if (::_wsopen_s(&fd, utf8_to_wide_path(path).c_str(), flags, _SH_DENYNO,
                        _S_IREAD | _S_IWRITE) != 0 || fd < 0)
            return false;
        HANDLE h = reinterpret_cast<HANDLE>(::_get_osfhandle(fd));
        if (h != INVALID_HANDLE_VALUE) {
            OVERLAPPED ov;
            std::memset(&ov, 0, sizeof(ov));
            ov.Offset = kLockOffsetLo;
            ov.OffsetHigh = kLockOffsetHi;
            if (::LockFileEx(h, LOCKFILE_EXCLUSIVE_LOCK | LOCKFILE_FAIL_IMMEDIATELY,
                             0, 1, 0, &ov)) {
                locked_ = true;
            } else {
                const DWORD e = ::GetLastError();
                if (e == ERROR_LOCK_VIOLATION || e == ERROR_SHARING_VIOLATION) {
                    ::_close(fd);
                    *why = kLockBusy;
                    return false;
                }
                *why = kLockUnsupported;
            }
        } else {
            *why = kLockUnsupported;
        }
        if (create && ::_chsize_s(fd, 0) != 0) { ::_close(fd); return false; }
        f_ = ::_fdopen(fd, "r+b");
#else
        const int flags = O_RDWR | (create ? O_CREAT : 0);
        int fd = ::open(path.c_str(), flags, 0666);
        if (fd < 0) return false;
        int rc = 0;
        do { rc = ::flock(fd, LOCK_EX | LOCK_NB); } while (rc != 0 && errno == EINTR);
        if (rc == 0) {
            locked_ = true;
        } else if (errno == EWOULDBLOCK || errno == EAGAIN || errno == EACCES) {
            ::close(fd);
            *why = kLockBusy;
            return false;
        } else {
            // Some network mounts have no flock at all. Refusing to open there
            // would trade a rare race for a filesystem the library cannot use.
            *why = kLockUnsupported;
        }
        if (create && ::ftruncate(fd, 0) != 0) { ::close(fd); return false; }
        f_ = ::fdopen(fd, "r+b");
#endif
        if (f_ == nullptr) {
            unlock_fd(fd);
#ifdef _WIN32
            ::_close(fd);
#else
            ::close(fd);
#endif
            locked_ = false;
            return false;
        }
        return true;
    }

    bool ok() const { return f_ != nullptr; }
    std::FILE* get() const { return f_; }
    void close() {
        if (f_) {
            if (locked_) {
#ifdef _WIN32
                unlock_fd(::_fileno(f_));
#else
                unlock_fd(::fileno(f_));
#endif
                locked_ = false;
            }
            std::fclose(f_);
            f_ = nullptr;
        }
    }

    // 64-bit throughout: `long` is 32 bits on Windows, and every object in a
    // container past 2 GiB is reached through exactly these two.
    bool seek(std::uint64_t off) {
        return fseek64(f_, static_cast<std::int64_t>(off), SEEK_SET) == 0;
    }
    std::uint64_t tell() { return static_cast<std::uint64_t>(ftell64(f_)); }
    std::uint64_t length() {
        // Asked once per element. Seeking to the end drops the buffer, and a
        // reader has to be faster than the commits of a busy writer.
        if (reading_) {
#ifdef _WIN32
            const std::int64_t n = ::_filelengthi64(::_fileno(f_));
            if (n >= 0) return static_cast<std::uint64_t>(n);
#else
            struct stat st;
            if (::fstat(::fileno(f_), &st) == 0) return static_cast<std::uint64_t>(st.st_size);
#endif
        }
        const std::uint64_t here = tell();
        std::fseek(f_, 0, SEEK_END);
        const std::uint64_t n = tell();
        seek(here);
        return n;
    }
    bool write(const void* p, std::size_t n) {
        return n == 0 || std::fwrite(p, 1, n, f_) == n;
    }
    bool read(void* p, std::size_t n) {
        return n == 0 || std::fread(p, 1, n, f_) == n;
    }
    bool at(std::uint64_t off, const void* p, std::size_t n) {
        return seek(off) && write(p, n);
    }
    void flush() { std::fflush(f_); }

private:
    static void unlock_fd(int fd) {
        if (fd < 0) return;
#ifdef _WIN32
        HANDLE h = reinterpret_cast<HANDLE>(::_get_osfhandle(fd));
        if (h == INVALID_HANDLE_VALUE) return;
        OVERLAPPED ov;
        std::memset(&ov, 0, sizeof(ov));
        ov.Offset = kLockOffsetLo;
        ov.OffsetHigh = kLockOffsetHi;
        ::UnlockFileEx(h, 0, 1, 0, &ov);
#else
        ::flock(fd, LOCK_UN);
#endif
    }

    std::FILE* f_ = nullptr;
    bool locked_ = false;
    bool reading_ = false;   ///< opened "rb": nothing of ours waits in the buffer
};
}  // namespace detail

namespace {
using detail::FileHandle;

/*!
 * \brief A fresh object identity: 53 random bits in a 64-bit element, never zero.
 *
 * \par The storage is a uint64 and stays one
 * Nothing is narrowed on disk. RFC 8794 makes an unsigned integer element a
 * whole ``uint64``, libebml's ``EbmlUInteger`` stores one, and Matroska
 * constrains its UIDs with ``range: not 0`` and nothing else. A ``FileUID``
 * here is written in eight octets whatever its value -- it has to be, because
 * it is the one element rewritten in place when an object relocates, and a
 * narrower replacement would shift every sibling after it. Any conformant
 * reader gets a uint64 and must treat it as one.
 *
 * \par The value is bounded, and why that is now belt-and-braces
 * What is bounded is the number this writer *chooses*, to 2\f$^{53}\f$ - 1.
 *
 * It was load-bearing when it was introduced: a `Number` in JavaScript and a
 * `numeric` in R are both IEEE doubles, so a wider uid came back from either
 * binding as a *different number* -- one naming no object, with
 * `f.read(f.add_file(...), 0, 4)` failing on "no object with that uid".
 *
 * Both bindings have since been fixed at the binding, which is where the fix
 * belonged: JavaScript routes 64-bit scalars through `BigInt` (see
 * ext/js/jsarrays.i -- the arrays always did), and R carries a uid as a
 * character string, the only thing base R holds exactly without `bit64` (see
 * the SWIGR typemaps in ext/python/Pto.i). A container from another writer that
 * uses the whole range is therefore read correctly everywhere.
 *
 * The bound stays because it costs nothing observable -- 9x10\f$^{15}\f$
 * identities, with uniqueness inside a file guaranteed by \ref unused_uid
 * rather than left to chance -- and because a uid that fits a double is one
 * fewer thing to get wrong in the next binding.
 *
 */
std::uint64_t random_uid() {
    static std::mt19937_64 rng(std::random_device{}());
    std::uint64_t v = 0;
    while (v == 0) v = rng() >> 11;      // 53 bits; see above
    return v;
}

/// A uid no object in `slots` already has. \see Impl::fresh_uid.
template <class Slots>
std::uint64_t unused_uid(const Slots& slots) {
    for (;;) {
        const std::uint64_t v = random_uid();
        bool taken = false;
        for (std::size_t i = 0; i < slots.size(); i++)
            if (slots[i].meta.uid == v) { taken = true; break; }
        if (!taken) return v;
    }
}

}  // namespace

// --- the model ---------------------------------------------------------------

struct File::Impl {
    FileHandle f;
    std::string path;
    std::uint64_t ebml_at = 0;       ///< where the EBML header starts (a bundle has a stub before it)
    std::uint64_t doctype_version = 0;
    int head_count = 0;              ///< SeekHeads found: 2 for this writer, 1 for an append-only one
    std::string err;
    bool writable = false;
    bool dirty = false;
    /// A StoreWriter is appending an object at the tail; nothing else may write.
    bool streaming = false;

    std::uint64_t seg_data = 0;        ///< first byte of Segment's data
    std::uint64_t seg_size_at = 0;     ///< where Segment's size VINT lives
    std::uint64_t seg_bytes = 0;       ///< Segment's data length
    /// Where the Segment ends for a reader, until the next \ref patch_segment_size.
    std::uint64_t seen_end = 0;
    std::uint64_t head_at[2] = {0, 0}; ///< the two SeekHead element offsets
    std::uint64_t head_total = 0;      ///< bytes each SeekHead element occupies
    /// The payload each index slot was reserved with. This writer reserves
    /// at least kSeekHeadReserve; another writer may have reserved more or less, and
    /// an index rewritten in place has to fill exactly the slot it found.
    std::uint64_t head_reserve[2] = {kSeekHeadReserve, kSeekHeadReserve};
    int live = 0;                      ///< which SeekHead is authoritative
    std::uint64_t generation = 0;

    // Metadata, held whole because it is kilobytes.
    std::vector<unsigned char> uuid;
    std::string title, muxing_app, writing_app;
    std::string banner;              ///< the PtoBanner text, carried across compact()
    long long created = 0;
    std::vector<PtoTag> tags;
    std::vector<PtoAnnotation> notes;

    /// One cue, plus the object it indexes. Flat rather than a map per uid:
    /// there are thousands of these at most and they are written as a flat list.
    struct CueEntry { std::uint64_t uid; PtoCue cue; };
    std::vector<CueEntry> cuepoints;

    struct Slot {
        PtoObject meta;
        std::uint64_t elem_at = 0;      ///< the Attachments element header
        std::uint64_t elem_bytes = 0;   ///< how much of the file it occupies
        std::uint64_t seg_size_at = 0;  ///< Attachments' size VINT
        std::uint64_t att_size_at = 0;  ///< AttachedFile's size VINT
        std::uint64_t data_size_at = 0; ///< FileData's size VINT
        std::uint64_t rows_at = 0;      ///< the row count's 8-octet payload, or 0
        std::uint64_t raw_size_at = 0;  ///< the raw size's 8-octet payload, or 0
        std::uint64_t slack_at = 0;     ///< a Void right after, or 0
        std::uint64_t slack_bytes = 0;
        /// True when other objects live in the same Attachments element, so
        /// this one cannot be updated or removed in place.
        bool shared = false;
    };
    std::vector<Slot> slots;

    // Where the relocatable metadata elements currently sit, so they can be
    // rewritten in place when they still fit.
    std::uint64_t info_at = 0, info_bytes = 0;
    std::uint64_t tags_at = 0, tags_bytes = 0;
    std::uint64_t notes_at = 0, notes_bytes = 0;
    std::uint64_t cues_at = 0, cues_bytes = 0;

    std::vector<std::pair<std::uint64_t, std::uint64_t> > freelist;

    /// Where the elements lie that the live index names. Their bytes stay as
    /// they are until the next index is in place: a session that dies before
    /// falls back to them, and a reader that opens the file now reads them.
    std::set<std::uint64_t> live_at;
    /// Space the next commit frees: given up since the last one, but the live
    /// index still names it, or left behind by a session that died.
    std::vector<std::pair<std::uint64_t, std::uint64_t> > retired;

    /// Whether a payload is padded onto a \ref kPayloadAlign boundary. Always,
    /// except while \ref File::compact is writing a `tight` copy.
    bool align_payloads = true;

    bool fail(const std::string& why) { err = why; return false; }

    /// One reading of the file; \see File::open.
    bool load(const std::string& filename, bool writable);
    /// Whether that reading met everything the live index names.
    bool whole = true;

    /// Fail out of \ref File::open or \ref File::create. Closing the file
    /// is the point: it drops the writer lock, so a container rejected halfway
    /// through parsing does not stay locked for the life of the process.
    bool fail_open(const std::string& why) { close_failed(); return fail(why); }
    /// The same, for a step that has already set \ref err.
    bool fail_open() { close_failed(); return false; }

    void close_failed() {
        f.close();
        writable = false;
        dirty = false;
    }

    Slot* find(std::uint64_t uid) {
        for (Slot& s : slots) if (s.meta.uid == uid) return &s;
        return nullptr;
    }
    const Slot* find(std::uint64_t uid) const {
        for (const Slot& s : slots) if (s.meta.uid == uid) return &s;
        return nullptr;
    }

    // -- free space ------------------------------------------------------------

    void release(std::uint64_t off, std::uint64_t bytes) {
        if (bytes < kMinVoid) return;
        if (live_at.count(off) != 0) {
            retired.push_back(std::make_pair(off, bytes));
            return;
        }
        // The Void goes in the file as well as in the list: an element left
        // lying there would be found again by the next open, and if it still
        // carried its uid it would be found TWICE.
        hole_start(off, off + bytes, true, true);
        freelist.push_back(std::make_pair(off, bytes));
        coalesce();
    }

    /// The index just written is the live one: remember what it names, and
    /// free what only the one before it named.
    void settle() {
        note_live();
        std::vector<std::pair<std::uint64_t, std::uint64_t> > old;
        old.swap(retired);
        for (std::size_t i = 0; i < old.size(); i++) release(old[i].first, old[i].second);
    }

    void note_live() {
        live_at.clear();
        const std::uint64_t top[4] = {info_at, tags_at, notes_at, cues_at};
        for (int i = 0; i < 4; i++)
            if (top[i] != 0) live_at.insert(top[i]);
        for (std::size_t i = 0; i < slots.size(); i++) live_at.insert(slots[i].elem_at);
    }

    /// Holes side by side are one, but none reaches over the Segment's end: a
    /// reader refuses an element that does.
    void coalesce() {
        std::sort(freelist.begin(), freelist.end());
        std::vector<std::pair<std::uint64_t, std::uint64_t> > out;
        for (std::size_t i = 0; i < freelist.size(); i++) {
            if (!out.empty() && out.back().first + out.back().second == freelist[i].first &&
                freelist[i].first != seen_end)
                out.back().second += freelist[i].second;
            else
                out.push_back(freelist[i]);
        }
        freelist.swap(out);
    }

    /*!
     * \brief Where the usable part of a hole begins; with `write`, make that part one Void.
     *
     * The file can be walked at every moment, by a reader now and by the next
     * session if this one dies here. A hole may be several elements side by
     * side; one header written over the first makes them one Void, and what is
     * then written further inside is hidden until that header changes.
     *
     * That write must not cross a block, \see kWriteBlock. Where the first header
     * lies too close to the end of one, the element there becomes a short Void
     * that stays, and the usable part begins behind it. It takes writes of one
     * octet: the second octet of its ID becomes the size of the short Void, so
     * nobody knows the element and readers step over it; the Void behind is
     * written inside it; then the first octet of the ID becomes a Void's.
     * \ref padding keeps new elements away from such places; older files have
     * them.
     *
     * \param zeros_too overwrite what is in it, \see write_void.
     * \return `end` if nothing of the hole can be used.
     */
    std::uint64_t hole_start(std::uint64_t at, std::uint64_t end, bool write, bool zeros_too = false) {
        while (at < end && left_in_block(at) < kVoidHeader) {
            bool is_void = false;
            const std::uint64_t total = free_element(at, end, &is_void);
            if (total == 0) return end;
            // Not shorter than the header it replaces, and past the boundary.
            const std::uint64_t skip = total < 32 ? total : 16;
            const unsigned char id = static_cast<unsigned char>(kVoid);
            const unsigned char size = static_cast<unsigned char>(0x80 | (skip - kMinVoid));
            if (write && ((!is_void && !f.at(at + 1, &size, 1)) ||
                          !write_void(at + skip, total - skip, false) ||
                          !(is_void ? f.at(at + 1, &size, 1) : f.at(at, &id, 1))))
                return end;
            at += skip;
        }
        if (write && at < end && !write_void(at, end - at, zeros_too)) return end;
        return at;
    }

    /// Octets of the element at `at`, or 0 if none begins there that ends by
    /// `end`, or one that no free run holds: a Void, or an ID of four octets.
    std::uint64_t free_element(std::uint64_t at, std::uint64_t end, bool* is_void);

    /// Room for one element: in a hole, or at the end of the Segment.
    struct Room {
        std::uint64_t at = 0;     ///< where it begins, padding included
        std::uint64_t pad = 0;    ///< octets of Void in front of the element
        std::uint64_t rest = 0;   ///< octets of the hole that stay free behind it
        bool hole = false;        ///< a reader sees it; \see lay
    };

    /*!
     * \brief Octets of Void to put at `at`, in front of an element.
     *
     * They bring the payload of an object onto its boundary, and they keep the
     * header inside one block (\see kWriteBlock): of an object all of it, because an
     * update in place rewrites its sizes together; of other elements what a
     * Void needs when they are freed.
     *
     * \param before_payload octets of an object's header; 0 for other elements.
     */
    std::uint64_t padding(std::uint64_t at, std::uint64_t before_payload) const {
        if (!align_payloads) return 0;
        const std::uint64_t together =
                before_payload == 0 || before_payload > kHeaderInBlock ? kVoidHeader : before_payload;
        std::uint64_t pad = before_payload == 0 ? 0 : align_pad(at + before_payload);
        if (left_in_block(at + pad) >= together) return pad;
        pad = left_in_block(at);
        if (before_payload == 0) return pad < kMinVoid ? kMinVoid : pad;
        pad += align_pad(at + pad + before_payload);
        return pad < kMinVoid ? pad + kPayloadAlign : pad;
    }

    /*!
     * \brief Room for `bytes`: a hole that fits, exactly or with room left for a
     *        Void, or the end of the Segment, which grows.
     *
     * The padding cannot be decided before the address is, and the address
     * cannot be chosen without knowing the padding -- a hole big enough for the
     * element may not be big enough once its own alignment is paid for. So the
     * two are worked out together, per candidate, and exactly `pad + bytes` is
     * claimed.
     */
    Room allocate(std::uint64_t bytes, std::uint64_t before_payload = 0) {
        Room r;
        for (std::size_t i = 0; i < freelist.size(); i++) {
            const std::uint64_t from = freelist[i].first, end = from + freelist[i].second;
            const std::uint64_t at = hole_start(from, end, false);
            const std::uint64_t pad = padding(at, before_payload), need = pad + bytes;
            const std::uint64_t have = end - at;
            if (have != need && have < need + kMinVoid) continue;
            if (hole_start(from, end, true) != at) continue;
            r.at = at;
            r.pad = pad;
            r.rest = have - need;
            r.hole = true;
            freelist.erase(freelist.begin() + i);
            if (r.rest != 0) freelist.insert(freelist.begin() + i, std::make_pair(at + need, r.rest));
            if (at != from) freelist.insert(freelist.begin() + i, std::make_pair(from, at - from));
            return r;
        }
        r.at = seg_data + seg_bytes;
        r.pad = padding(r.at, before_payload);
        seg_bytes += r.pad + bytes;
        return r;
    }

    /*!
     * \brief Write an element into its room, so that it is there or not there.
     *
     * In a hole a reader sees one Void until the element is complete: what lies
     * behind the header of that Void is written first, and the octets the
     * header took last, in one write. What stays free behind the element gets a
     * header of its own before that; without one the next walk would read old
     * bytes there and report damage in a healthy file.
     *
     * At the end of the Segment nobody looks before the Segment's size says so.
     *
     * \param e the element, or what comes before its payload.
     * \param payload octets `emit` writes behind `e`.
     * \param reserve octets behind them to keep as a Void, part of the room.
     */
    bool lay(const Room& r, const Buf& e, std::uint64_t payload = 0, std::uint64_t reserve = 0,
             const std::function<bool(FileHandle&)>& emit = nullptr) {
        Buf b;
        if (r.pad != 0 && !put_void(b, r.pad)) return false;
        b.raw(e.b.data(), e.b.size());
        const std::uint64_t end = r.at + b.b.size() + payload;
        if (r.hole) {
            const std::uint64_t rest_at = end + reserve;
            // Behind an element shorter than the old header: in the same write.
            const bool together = rest_at < r.at + kVoidHeader;
            if (r.rest != 0 && !(together ? put_void(b, r.rest, false) : write_void(rest_at, r.rest, false)))
                return false;
            if (reserve != 0 && !write_void(end, reserve)) return false;
        }
        const std::size_t last =
                r.hole ? static_cast<std::size_t>(std::min<std::uint64_t>(kVoidHeader, b.b.size())) : 0;
        if (!f.at(r.at + last, b.b.data() + last, b.b.size() - last)) return false;
        if (emit && !emit(f)) return false;
        if (!r.hole) return reserve == 0 || write_void(end, reserve);
        return f.at(r.at, b.b.data(), last);
    }

    /// Room that was not filled after all. In a hole nothing of the attempt
    /// shows; at the end the next commit must not find a gap.
    void give_back(const Room& r, std::uint64_t bytes) {
        if (!r.hole) write_void(r.at, r.pad + bytes);
        freelist.push_back(std::make_pair(r.at, r.pad + bytes));
        coalesce();
    }

    /// Payload octets of a Void that must occupy exactly `total` bytes. A wider
    /// size VINT means a shorter payload, and for some totals only one width
    /// works out at all.
    static std::uint64_t void_payload_for(std::uint64_t total) {
        for (int octets = 1; octets <= 8; octets++) {
            if (total < 1 + static_cast<std::uint64_t>(octets)) continue;
            const std::uint64_t payload = total - 1 - octets;
            if (size_octets(payload) <= octets) return payload;
        }
        return 0;
    }

    /// \param zeros_too false writes the header alone, over space that is free anyway.
    bool write_void(std::uint64_t at, std::uint64_t total, bool zeros_too = true) {
        if (total == 0) return true;
        Buf v;
        if (!put_void(v, total, false)) return false;
        return f.at(at, v.b.data(), v.b.size()) &&
               (!zeros_too || write_zeros(total - v.b.size()));
    }

    /// `n` zeros where the file stands, in blocks: a freed object can be gigabytes.
    bool write_zeros(std::uint64_t n) {
        static const unsigned char zeros[1u << 16] = {0};
        for (std::uint64_t part = 0; n != 0; n -= part) {
            part = std::min<std::uint64_t>(n, sizeof(zeros));
            if (!f.write(zeros, static_cast<std::size_t>(part))) return false;
        }
        return true;
    }

    bool put_void(Buf& v, std::uint64_t total, bool zeros_too = true) {
        if (total < kMinVoid) return fail("a gap of one octet cannot hold a Void");
        v.put_id(kVoid);
        // The size VINT has to be chosen so id + size + payload lands exactly on
        // `total`: a wider VINT means a shorter payload, and for some totals only
        // one width works out.
        std::uint64_t payload = 0;
        int octets = 1;
        for (octets = 1; octets <= 8; octets++) {
            if (total < 1 + static_cast<std::uint64_t>(octets)) continue;
            payload = total - 1 - octets;
            if (size_octets(payload) <= octets) break;
        }
        if (octets > 8) return fail("cannot express a Void of that size");
        v.put_size(payload, octets);
        if (zeros_too) v.b.resize(v.b.size() + static_cast<std::size_t>(payload), 0);
        return true;
    }

    // -- serialising the metadata ------------------------------------------------

    Buf build_info() const {
        Buf c;
        if (!uuid.empty()) c.bytes_elem(kSegmentUUID, uuid.data(), uuid.size());
        if (!title.empty()) c.text_elem(kTitle, title);
        if (!muxing_app.empty()) c.text_elem(kMuxingApp, muxing_app);
        if (!writing_app.empty()) c.text_elem(kWritingApp, writing_app);
        if (created != 0) { c.put_id(kDateUTC); c.put_size(8);
                            c.be(static_cast<std::uint64_t>(created), 8); }
        Buf e;
        e.master(kInfo, c);
        return e;
    }

    static void tag_value(Buf& s, const PtoTag& t) {
        switch (t.type) {
            case PtoType::Empty: break;
            case PtoType::UInt: s.uint_elem(kPtoTagUInt, t.u); break;
            case PtoType::Int: s.int_elem(kPtoTagInt, t.i); break;
            case PtoType::Float: s.float_elem(kPtoTagFloat, t.d); break;
            case PtoType::Date: s.put_id(kPtoTagDate); s.put_size(8);
                                s.be(static_cast<std::uint64_t>(t.i), 8); break;
            case PtoType::Text: s.text_elem(kTagString, t.text); break;
            case PtoType::Bytes: s.bytes_elem(kTagBinary, t.bytes.data(), t.bytes.size());
                                 break;
            case PtoType::UID: s.uint_elem(kPtoTagUID, t.u); break;
            case PtoType::UIDs: {
                Buf a;
                for (std::size_t i = 0; i < t.uids.size(); i++) a.be(t.uids[i], 8);
                s.bytes_elem(kPtoTagUIDs, a.b.data(), a.b.size());
                break;
            }
            case PtoType::Floats: {
                Buf a;
                for (std::size_t i = 0; i < t.floats.size(); i++) {
                    std::uint64_t bits;
                    std::memcpy(&bits, &t.floats[i], 8);
                    a.be(bits, 8);
                }
                s.bytes_elem(kPtoTagFloats, a.b.data(), a.b.size());
                break;
            }
            case PtoType::Ints: {
                Buf a;
                for (std::size_t i = 0; i < t.ints.size(); i++)
                    a.be(static_cast<std::uint64_t>(t.ints[i]), 8);
                s.bytes_elem(kPtoTagInts, a.b.data(), a.b.size());
                break;
            }
        }
    }

    Buf build_tags() const {
        Buf all;
        for (std::size_t k = 0; k < tags.size(); k++) {
            const PtoTag& t = tags[k];
            Buf targets;
            if (t.target != 0) targets.uint_elem(kTagAttachUID, t.target);
            Buf simple;
            simple.text_elem(kTagName, t.name);
            tag_value(simple, t);
            if (t.index != -1) simple.int_elem(kPtoTagIndex, t.index);
            if (t.source_type != 0) simple.uint_elem(kPtoTagSrcType, t.source_type);
            Buf one;
            one.master(kTargets, targets);
            one.master(kSimpleTag, simple);
            all.master(kTag, one);
        }
        Buf e;
        e.master(kTags, all);
        return e;
    }

    Buf build_notes() const {
        Buf all;
        for (std::size_t k = 0; k < notes.size(); k++) {
            const PtoAnnotation& a = notes[k];
            Buf one;
            if (a.target != 0) one.uint_elem(kPtoAnnTarget, a.target);
            if (a.last_row != 0) {
                one.uint_elem(kPtoAnnFirstRow, a.first_row);
                one.uint_elem(kPtoAnnLastRow, a.last_row);
            }
            if (!a.text.empty()) one.text_elem(kPtoAnnText, a.text);
            if (!a.author.empty()) one.text_elem(kPtoAnnAuthor, a.author);
            if (a.when != 0) { one.put_id(kPtoAnnDate); one.put_size(8);
                               one.be(static_cast<std::uint64_t>(a.when), 8); }
            all.master(kPtoAnnotation, one);
        }
        Buf e;
        e.master(kPtoAnnotations, all);
        return e;
    }

    /*!
     * \brief The cue table, as Matroska's `Cues` holding Matroska's `CuePoint`s.
     *
     * The element ID is Matroska's because the job is Matroska's: an index that
     * says where in a stream something is. What sits inside a CuePoint is ours,
     * since Matroska's cues address a timecode in a track and these address an
     * event ordinal in a payload.
     */
    Buf build_cuepoints() const {
        Buf all;
        for (std::size_t k = 0; k < cuepoints.size(); k++) {
            const CueEntry& c = cuepoints[k];
            Buf one;
            one.uint_elem(kPtoCueUID, c.uid);
            one.uint_elem(kPtoCueEvent, c.cue.event);
            one.uint_elem(kPtoCueOffset, c.cue.offset);
            if (c.cue.time != 0) one.uint_elem(kPtoCueTime, c.cue.time);
            all.master(kCuePoint, one);
        }
        Buf e;
        e.master(kCues, all);
        return e;
    }

    /// Forget an object's cues. Anything that moves or rewrites a payload has
    /// to: a cue into bytes that changed is worse than no cue at all.
    void drop_cues(std::uint64_t uid) {
        std::vector<CueEntry> keep;
        for (std::size_t k = 0; k < cuepoints.size(); k++)
            if (cuepoints[k].uid != uid) keep.push_back(cuepoints[k]);
        if (keep.size() != cuepoints.size()) { cuepoints.swap(keep); dirty = true; }
    }

    /*!
     * \brief Lay down one object: the header, then `n` payload bytes from `emit`.
     *
     * The one place an object is written. `emit` is handed the file positioned
     * at the payload and writes exactly `n` bytes -- from a caller's buffer for
     * \ref File::add, from another file for \ref File::add_file. The
     * header is written first precisely so the payload can be streamed after
     * it, and a gigabyte never goes through a buffer either way.
     *
     * \return the new object's uid, or 0.
     */
    std::uint64_t emit_object(const std::string& kind, const std::string& encoding,
                              const std::string& name, std::uint64_t n,
                              std::uint64_t reserve,
                              const std::function<bool(FileHandle&)>& emit,
                              const std::string& media_type = std::string(),
                              std::uint64_t rows = 0, std::uint64_t raw_size = 0) {
        err.clear();
        if (!writable) { fail("opened read-only"); return 0; }
        if (streaming) { fail("a store is being streamed into the container"); return 0; }
        // A name is a relative path to disassemble, so refuse one that could
        // not be unpacked safely rather than writing a container whose only
        // honest reader is one that rejects it.
        {
            const std::string bad = why_name_cannot_be_written(name);
            if (!bad.empty()) { fail(bad); return 0; }
        }

        Slot s;
        s.meta.uid = unused_uid(slots);
        s.meta.kind = kind;
        s.meta.encoding = encoding;
        s.meta.name = name;
        s.meta.media_type = media_type;
        s.meta.size = n;
        s.meta.rows = rows;
        s.meta.raw_size = raw_size;

        Buf head;
        head.uint_elem_fixed(kFileUID, s.meta.uid, kUidOctets);
        head.text_elem(kPtoKind, kind);
        head.text_elem(kPtoEncoding, encoding);
        if (!name.empty()) head.text_elem(kFileName, name);
        if (!media_type.empty()) head.text_elem(kFileMedia, media_type);
        // Fixed width, so it can be rewritten in place when the payload is
        // replaced; before the row count, which stays last.
        std::size_t raw_size_back = 0;
        if (raw_size != 0) {
            head.uint_elem_fixed(kPtoRawSize, raw_size, 8);
            raw_size_back = head.b.size() - 8;
        }
        // Fixed width and last in the header, so the payload position is
        // head-relative and the count can be rewritten in place later.
        if (rows != 0) head.uint_elem_fixed(kPtoRowCount, rows, 8);

        const std::uint64_t att_payload =
                head.b.size() + id_octets(kFileData) + kWideSize + n;
        const std::uint64_t att_total = id_octets(kAttachedFile) + kWideSize + att_payload;
        const std::uint64_t elem_total = id_octets(kAttachments) + kWideSize + att_total;

        if (reserve != 0 && reserve < kMinVoid) reserve = kMinVoid;

        const std::uint64_t before_payload = header_before_payload(head.b.size());
        Buf prefix;
        prefix.put_id(kAttachments);
        prefix.put_size(att_total, kWideSize);
        prefix.put_id(kAttachedFile);
        prefix.put_size(att_payload, kWideSize);
        prefix.raw(head.b.data(), head.b.size());
        prefix.put_id(kFileData);
        prefix.put_size(n, kWideSize);
        // The arithmetic above and the bytes just built must agree, or the
        // payload lands somewhere other than where it was aligned to.
        if (prefix.b.size() != before_payload) {
            fail("internal: the object header is not the size it was computed to be");
            return 0;
        }
        const Room room = allocate(elem_total + reserve, before_payload);
        const std::uint64_t at = room.at + room.pad;
        s.elem_at = at;
        s.elem_bytes = elem_total;
        s.seg_size_at = at + id_octets(kAttachments);
        s.att_size_at = s.seg_size_at + kWideSize + id_octets(kAttachedFile);
        s.data_size_at = at + prefix.b.size() - kWideSize;
        s.meta.offset = at + prefix.b.size();
        if (rows != 0) s.rows_at = s.att_size_at + kWideSize + head.b.size() - 8;
        if (raw_size != 0) s.raw_size_at = s.att_size_at + kWideSize + raw_size_back;

        if (!lay(room, prefix, n, reserve, emit)) {
            const std::string why = err.empty() ? "write failed" : err;
            give_back(room, elem_total + reserve);
            fail(why);
            return 0;
        }
        s.slack_at = reserve ? at + elem_total : 0;
        s.slack_bytes = reserve;
        s.meta.capacity = n + reserve;

        slots.push_back(s);
        dirty = true;
        return s.meta.uid;
    }

    /*!
     * \brief \ref emit_object with the payload coming from a file on disk.
     *
     * Behind both \ref File::add_file and \ref File::attach, which differ
     * only in who decided what the object is.
     */
    std::uint64_t add_path(const std::string& kind, const std::string& encoding,
                           const std::string& name, const std::string& media_type,
                           const std::string& path, std::uint64_t reserve) {
        err.clear();

        std::error_code ec;
        const std::uintmax_t n =
                detail::fs::file_size(detail::fs::u8path(path), ec);
        if (ec) { fail("cannot size " + path + ": " + ec.message()); return 0; }

        FileHandle in;
        if (!in.open(path, "rb")) { fail("cannot open " + path); return 0; }

        // The only difference from add: where the bytes come from. In blocks, so
        // embedding a four-gigabyte instrument file costs a megabyte of memory.
        return emit_object(kind, encoding, name, n, reserve, [&](FileHandle& out) {
            std::vector<unsigned char> chunk(1u << 20);
            std::uint64_t left = n;
            while (left > 0) {
                const std::size_t take =
                        static_cast<std::size_t>(left < chunk.size() ? left : chunk.size());
                if (!in.read(chunk.data(), take)) return fail("could not read " + path);
                if (!out.write(chunk.data(), take)) return fail("write failed");
                left -= take;
            }
            return true;
        }, media_type);
    }

    /// Whether the file holds exactly `e` at `at`.
    bool holds(std::uint64_t at, const Buf& e) {
        std::vector<unsigned char> have(e.b.size());
        return f.seek(at) && f.read(have.data(), have.size()) && have == e.b;
    }

    /*!
     * \brief Write one of the four metadata elements.
     *
     * What the live index names is not touched: a changed element goes
     * somewhere else, and its old space is free after the next index is
     * written. Written over, a crash before that index would leave the live one
     * pointing at half of the new element or at a Void, and the names and tags
     * of every object would be gone.
     */
    bool place(const Buf& e, std::uint64_t* at, std::uint64_t* bytes) {
        const std::uint64_t need = e.b.size();
        if (*at != 0 && need == *bytes && holds(*at, e)) return true;
        if (*at != 0) release(*at, *bytes);
        *at = *bytes = 0;
        const Room room = allocate(need);
        if (!lay(room, e)) {
            give_back(room, need);
            return fail("write failed");
        }
        *at = room.at + room.pad;
        *bytes = need;
        return true;
    }

    // -- the index ---------------------------------------------------------------

    Buf build_seekhead(std::uint64_t gen) const {
        Buf seeks;
        struct { std::uint32_t id; std::uint64_t at; } top[4] = {
            {kInfo, info_at}, {kTags, tags_at}, {kPtoAnnotations, notes_at},
            {kCues, cues_at}};
        for (int i = 0; i < 4; i++) {
            if (top[i].at == 0) continue;
            Buf s;
            Buf idb;
            idb.put_id(top[i].id);
            s.bytes_elem(kSeekID, idb.b.data(), idb.b.size());
            s.uint_elem(kSeekPosition, top[i].at - seg_data);
            seeks.master(kSeek, s);
        }
        for (std::size_t i = 0; i < slots.size(); i++) {
            Buf s;
            Buf idb;
            idb.put_id(kAttachedFile);
            s.bytes_elem(kSeekID, idb.b.data(), idb.b.size());
            s.uint_elem(kPtoSeekUID, slots[i].meta.uid);
            s.uint_elem(kSeekPosition, slots[i].elem_at - seg_data);
            seeks.master(kSeek, s);
        }

        Buf body;
        body.uint_elem(kPtoGeneration, gen);
        body.raw(seeks.b.data(), seeks.b.size());
        return body;
    }

    bool seekhead_fits(int which, const Buf& body) {
        const std::uint64_t need = 6 + body.b.size();
        const std::uint64_t reserve = head_reserve[which];
        if (need > reserve || (need != reserve && reserve - need < kMinVoid))
            return fail("the index outgrew its reserved space; compact the file");
        return true;
    }

    /*!
     * \brief Write one index where it lies, padded out to its reserved size.
     *
     * The CRC-32 covers every other child of the SeekHead, INCLUDING the Void
     * that pads it -- which is what RFC 8794 says ("all sibling data except
     * itself") and therefore what a generic EBML tool will check. Covering only
     * the useful part would have been self-consistent and wrong.
     */
    bool write_seekhead(int which, std::uint64_t gen) {
        const std::size_t crc_bytes = 1 + 1 + 4;      // id, size, the checksum
        const std::uint64_t reserve = head_reserve[which];
        Buf body = build_seekhead(gen);
        if (!seekhead_fits(which, body)) return false;

        const std::uint64_t pad = reserve - crc_bytes - body.b.size();
        if (pad != 0) {
            Buf v;
            const std::uint64_t payload = void_payload_for(pad);
            v.put_id(kVoid);
            v.put_size(payload, static_cast<int>(pad - 1 - payload));
            v.b.resize(v.b.size() + static_cast<std::size_t>(payload), 0);
            body.raw(v.b.data(), v.b.size());
        }

        Buf e;
        e.put_id(kSeekHead);
        e.put_size(reserve, kWideSize);
        const std::uint32_t crc = crc32_ebml(body.b.data(), body.b.size());
        const unsigned char le[4] = {static_cast<unsigned char>(crc & 0xFF),
                                     static_cast<unsigned char>((crc >> 8) & 0xFF),
                                     static_cast<unsigned char>((crc >> 16) & 0xFF),
                                     static_cast<unsigned char>((crc >> 24) & 0xFF)};
        e.bytes_elem(kCRC32, le, 4);
        e.raw(body.b.data(), body.b.size());
        return f.at(head_at[which], e.b.data(), e.b.size()) ? true : fail("write failed");
    }

    /*!
     * \brief Move the end of the Segment to where the file ends now.
     *
     * One write, unless a stub in front of the container puts a block boundary
     * inside the eight octets (\see kWriteBlock). Then it is two, and between them
     * the size must be one that can be read: not below the old one and not past
     * the end of the file. That holds if the octets behind the boundary do not
     * become smaller; where they would, free space at the end makes up for it.
     */
    bool patch_segment_size() {
        const std::uint64_t first = std::min<std::uint64_t>(left_in_block(seg_size_at), kWideSize);
        if (first < kWideSize) {
            unsigned char was[kWideSize];
            if (!f.seek(seg_size_at) || !f.read(was, sizeof(was))) return false;
            const std::uint64_t unit = 1ULL << (8 * (kWideSize - first));
            std::uint64_t low = 0;
            for (std::uint64_t i = first; i < kWideSize; i++) low = (low << 8) | was[i];
            if (seg_bytes % unit < low) {
                std::uint64_t more = low - seg_bytes % unit;
                if (more < kMinVoid) more += unit;
                const std::uint64_t end = seg_data + seg_bytes;
                const unsigned char zero = 0;
                if (!write_void(end, more, false) || !f.at(end + more - 1, &zero, 1)) return false;
                freelist.push_back(std::make_pair(end, more));
                coalesce();
                seg_bytes += more;
            }
        }
        Buf s;
        s.put_size(seg_bytes, kWideSize);
        if (!f.at(seg_size_at, s.b.data(), static_cast<std::size_t>(first)) ||
            (first != kWideSize && !f.at(seg_size_at + first, s.b.data() + first,
                                         static_cast<std::size_t>(kWideSize - first))))
            return false;
        seen_end = seg_data + seg_bytes;
        return true;
    }
};

// --- construction ------------------------------------------------------------

File::File() : p_(new Impl) {}
File::~File() { delete p_; }

bool File::is_open() const { return p_->f.ok(); }

File::Mode File::mode() const {
    if (!p_->f.ok()) return Mode::ReadOnly;
    return p_->writable ? Mode::ReadWrite : Mode::ReadOnly;
}
const std::string& File::filename() const { return p_->path; }
const std::string& File::error() const { return p_->err; }
/// Releases the writer lock. Clearing `writable` with it keeps a later `update`
/// from taking the write path on a file that is no longer there.
void File::close() {
    p_->f.close();
    p_->writable = false;
    p_->dirty = false;
}

/// The index payload `max_objects` objects need, never less than
/// kSeekHeadReserve. Every entry is sized at its widest -- the largest uid and
/// offset -- so the bound holds wherever the objects end up.
std::uint64_t seekhead_reserve_for(std::size_t max_objects) {
    Buf idb;
    idb.put_id(kAttachedFile);
    Buf s;
    s.bytes_elem(kSeekID, idb.b.data(), idb.b.size());
    s.uint_elem(kPtoSeekUID, ~std::uint64_t(0));
    s.uint_elem(kSeekPosition, ~std::uint64_t(0));
    Buf entry;
    entry.master(kSeek, s);
    // CRC, generation, the four top-level entries, the smallest Void; each
    // top-level entry is no wider than an object's.
    Buf gen;
    gen.uint_elem(kPtoGeneration, ~std::uint64_t(0));
    const std::uint64_t fixed = 6 + gen.b.size() + 4 * entry.b.size() + kMinVoid;
    const std::uint64_t need = fixed + static_cast<std::uint64_t>(max_objects) * entry.b.size();
    return std::max(need, kSeekHeadReserve);
}

bool File::create(const std::string& filename, const std::string& title,
                  const std::string& banner, std::size_t max_objects) {
    Impl& m = *p_;
    m.err.clear();
    FileHandle::LockResult lock = FileHandle::kLockTaken;
    if (!m.f.open_exclusive(filename, true, &lock)) {
        if (lock == FileHandle::kLockBusy)
            return m.fail(filename + " is open for writing elsewhere");
        return m.fail("cannot create " + filename + ": " + std::strerror(errno));
    }
    m.path = filename;
    m.writable = true;
    m.slots.clear();
    m.tags.clear();
    m.notes.clear();
    m.freelist.clear();
    m.live_at.clear();
    m.retired.clear();
    m.title = title;
    m.muxing_app = "ptolib " PTOLIB_VERSION_STRING;
    m.writing_app.clear();
    m.created = 0;
    m.generation = 0;
    m.live = 1;                       // so the first commit writes slot 0

    m.uuid.resize(16);
    {
        static std::mt19937_64 rng(std::random_device{}());
        for (int i = 0; i < 2; i++) {
            const std::uint64_t v = rng();
            std::memcpy(&m.uuid[i * 8], &v, 8);
        }
    }

    Buf head;
    {
        Buf c;
        c.uint_elem(kEBMLVersion, 1);
        c.uint_elem(kEBMLReadVersion, 1);
        c.uint_elem(kEBMLMaxIDLength, 4);
        c.uint_elem(kEBMLMaxSizeLen, 8);
        c.text_elem(kDocType, "pto");
        // 2 since cues exist; the READ version stays 1, because a cue is an
        // element a 1.0 reader skips by size and is none the worse for missing.
        c.uint_elem(kDocTypeVersion, 2);
        m.doctype_version = 2;
        c.uint_elem(kDocTypeReadVer, 1);
        head.master(kEBML, c);
    }
    if (!m.f.at(0, head.b.data(), head.b.size())) return m.fail_open("write failed");

    Buf seg;
    seg.put_id(kSegment);
    seg.put_size(0, kWideSize);
    m.seg_size_at = head.b.size() + id_octets(kSegment);
    if (!m.f.write(seg.b.data(), seg.b.size())) return m.fail_open("write failed");
    m.seg_data = m.seg_size_at + kWideSize;
    m.seg_bytes = 0;

    m.banner = banner;
    if (!banner.empty()) {
        Buf b;
        b.text_elem(kPtoBanner, banner);
        if (!m.f.write(b.b.data(), b.b.size())) return m.fail_open("write failed");
        m.seg_bytes += b.b.size();
    }

    // The two indexes come first, each with room to be rewritten where it lies.
    const std::uint64_t reserve = seekhead_reserve_for(max_objects);
    const std::uint64_t total = id_octets(kSeekHead) + kWideSize + reserve;
    m.head_total = total;
    for (int i = 0; i < 2; i++) {
        m.head_at[i] = m.seg_data + m.seg_bytes;
        m.head_reserve[i] = reserve;
        m.seg_bytes += total;
        Buf e;
        e.put_id(kSeekHead);
        e.put_size(reserve, kWideSize);
        if (!m.f.at(m.head_at[i], e.b.data(), e.b.size())) return m.fail_open("write failed");
        if (!m.write_void(m.head_at[i] + e.b.size(), reserve)) return m.fail_open();
    }
    // An empty but valid index, rather than a full commit: committing here
    // would place an Info element before the caller has set anything, and the
    // next commit would then have to move it and leave a hole behind. A file
    // that was just created should not already need compacting.
    if (!m.write_seekhead(0, 1)) return m.fail_open();
    m.live = 0;
    m.generation = 1;
    if (!m.patch_segment_size()) return m.fail_open("write failed");
    m.f.flush();
    m.dirty = true;
    return true;
}

// --- reading a file back ------------------------------------------------------

namespace {

/// Read a whole element's payload, given where its header starts.
bool read_element(FileHandle& f, std::uint64_t at, std::uint32_t* id,
                  std::vector<unsigned char>* payload, std::uint64_t* total,
                  std::uint64_t* size_at) {
    unsigned char head[16];
    if (!f.seek(at) || !f.read(head, 1)) return false;
    int len = 1;
    while (len <= 4 && !(head[0] & (0x80 >> (len - 1)))) len++;
    if (len > 4) return false;
    if (len > 1 && !f.read(head + 1, len - 1)) return false;
    std::uint32_t v = 0;
    for (int k = 0; k < len; k++) v = (v << 8) | head[k];

    unsigned char sz[8];
    if (!f.read(sz, 1)) return false;
    int slen = 1;
    while (slen <= 8 && !(sz[0] & (0x80 >> (slen - 1)))) slen++;
    if (slen > 8) return false;
    if (slen > 1 && !f.read(sz + 1, slen - 1)) return false;
    std::uint64_t n = sz[0] & (0xFF >> slen);
    for (int k = 1; k < slen; k++) n = (n << 8) | sz[k];
    if (n == ((1ULL << (7 * slen)) - 1)) return false;

    // A Data Size is read out of the file, so it is whatever the file says --
    // including, in a corrupted or hostile one, a number far larger than the
    // file itself. Everything sized from it has to be bounded by what the file
    // can actually contain before a byte of it is believed: allocating first
    // and discovering the truncation on the read is how a one-byte corruption
    // becomes an out-of-memory kill rather than "this file is damaged".
    //
    // This is the rule libebml carries SafeReadIOCallback for, applied at the
    // only place PTO sizes an allocation from untrusted input.
    const std::uint64_t end = f.length();
    if (n > end || at > end - n || at + len + slen + n > end) return false;

    *id = v;
    *total = len + slen + n;
    if (size_at) *size_at = at + len;
    if (payload != nullptr) {
        payload->resize(static_cast<std::size_t>(n));
        if (!f.read(payload->data(), payload->size())) return false;
    }
    return true;
}

bool read_element_head(FileHandle& f, std::uint64_t at, std::uint32_t* id,
                       std::uint64_t* payload_at, std::uint64_t* payload_bytes,
                       std::uint64_t* size_at) {
    std::uint64_t total = 0, sat = 0;
    if (!read_element(f, at, id, nullptr, &total, &sat)) return false;
    // the size's own width, from its first byte
    unsigned char first = 0;
    if (!f.seek(sat) || !f.read(&first, 1)) return false;
    int slen = 1;
    while (slen <= 8 && !(first & (0x80 >> (slen - 1)))) slen++;
    *payload_at = sat + static_cast<std::uint64_t>(slen);
    *payload_bytes = at + total - *payload_at;
    if (size_at) *size_at = sat;
    return true;
}


}  // namespace

std::uint64_t File::Impl::free_element(std::uint64_t at, std::uint64_t end, bool* is_void) {
    std::uint32_t id = 0;
    std::uint64_t total = 0, size_at = 0;
    if (!read_element(f, at, &id, nullptr, &total, &size_at) || total > end - at) return 0;
    *is_void = id == kVoid;
    return *is_void || size_at - at == 4 ? total : 0;
}

namespace {

/*!
 * \brief Where the EBML header begins: 0, or the offset of an executable stub's
 *        end in a bundle. Returns false when no EBML header is in the first
 *        8 MiB.
 *
 * Looks for the four magic octets and validates each hit as an element with a
 * small header -- never tries to decode an element at every offset, because
 * garbage decodes to enormous Data Sizes and an attempt per byte over a
 * multi-megabyte non-container took minutes.
 */
bool find_ebml_header(FileHandle& f, std::uint64_t* at) {
    std::uint32_t id = 0;
    std::uint64_t total = 0;
    const std::uint64_t len = f.length();
    auto ok_at = [&](std::uint64_t off) -> bool {
        // total is header + payload; a real EBML header is a few dozen octets.
        return read_element(f, off, &id, nullptr, &total, nullptr) && id == kEBML && total <= 4096;
    };
    if (ok_at(0)) { *at = 0; return true; }
    const std::uint64_t max_bytes = len > 8388608 ? 8388608 : len;
    if (max_bytes < 8) return false;
    std::vector<unsigned char> head(static_cast<std::size_t>(max_bytes));
    if (!f.seek(0) || !f.read(head.data(), head.size())) return false;
    static const unsigned char magic[4] = {0x1A, 0x45, 0xDF, 0xA3};
    for (std::size_t off = 1; off + 4 <= head.size();) {
        const void* hit = std::memchr(head.data() + off, 0x1A, head.size() - off - 3);
        if (hit == nullptr) break;
        off = static_cast<std::size_t>(static_cast<const unsigned char*>(hit) - head.data());
        if (std::memcmp(head.data() + off, magic, 4) == 0 && ok_at(off)) { *at = off; return true; }
        off++;
    }
    return false;
}

/*!
 * \brief The first bytes of both indexes, checksum and generation among them.
 *
 * They change with every commit, so equal bytes before and after reading the
 * rest say that no commit came in between. Empty when they cannot be found.
 */
std::vector<unsigned char> index_state(const std::string& filename) {
    std::vector<unsigned char> out;
    FileHandle f;
    std::uint64_t at = 0, total = 0, size_at = 0;
    std::uint32_t id = 0;
    if (!f.open(filename, "rb") || !find_ebml_header(f, &at)) return out;
    if (!read_element(f, at, &id, nullptr, &total, nullptr)) return out;
    at += total;
    if (!read_element(f, at, &id, nullptr, &total, &size_at) || id != kSegment) return out;
    const std::uint64_t end = at + total;
    for (at = size_at + kWideSize; at < end; at += total) {
        if (!read_element(f, at, &id, nullptr, &total, nullptr) || total == 0) break;
        if (id == kPtoBanner || id == kVoid) continue;
        if (id != kSeekHead) break;
        unsigned char head[64];
        const std::size_t n = static_cast<std::size_t>(total < sizeof(head) ? total : sizeof(head));
        if (!f.seek(at) || !f.read(head, n)) break;
        out.insert(out.end(), head, head + n);
    }
    return out;
}

/// An element that a session was about to free when it died, \see
/// File::Impl::hole_start.
bool half_freed(std::uint32_t id) {
    const std::uint32_t second = (id >> 16) & 0xFF;
    if (second < 0x80 || second >= 0xA0) return false;
    for (std::uint32_t whole : {kInfo, kAttachments, kTags, kPtoAnnotations, kCues})
        if (((id ^ whole) & 0xFF00FFFFu) == 0) return true;
    return false;
}

/// How long a reader starts again because a writer committed meanwhile, and
/// how often in a row when the file looks damaged but no commit came in between.
const std::chrono::seconds kReadAgain(5);
const int kLookAgain = 20;

}  // namespace

bool File::open(const std::string& filename, bool writable) {
    if (writable) return p_->load(filename, true);
    // A reader takes no lock. A commit while it reads frees what the index it
    // began with names, so it reads again until none came in between. Parts of
    // two states are never handed out as one.
    const std::chrono::steady_clock::time_point end = std::chrono::steady_clock::now() + kReadAgain;
    std::vector<unsigned char> before = index_state(filename);
    for (int looks = 0;;) {
        const bool ok = p_->load(filename, false);
        std::vector<unsigned char> after = index_state(filename);
        if (after == before) {
            // Free space is written to before a commit. Walking through it at
            // that moment can end in the middle of an element.
            if ((ok && p_->whole) || before.empty() || ++looks == kLookAgain) return ok;
            std::this_thread::sleep_for(std::chrono::milliseconds(1));
            continue;
        }
        if (std::chrono::steady_clock::now() > end)
            return p_->fail_open(filename + " is written to without a pause; it could not be read as a whole");
        before.swap(after);
        looks = 0;
    }
}

bool File::Impl::load(const std::string& filename, bool writable) {
    Impl& m = *this;
    m.err.clear();
    if (writable) {
        // A writer takes the container; a reader never does. A viewer open
        // while an analysis writes is the normal case, and the format already
        // has the reader seeing the pre-commit state.
        FileHandle::LockResult lock = FileHandle::kLockTaken;
        if (!m.f.open_exclusive(filename, false, &lock)) {
            if (lock == FileHandle::kLockBusy)
                return m.fail(filename + " is open for writing elsewhere");
            // Which open failed, and why the OS says it did: the two branches
            // used the same words, so a failure here could not be told from a
            // failure to read and every diagnosis started by guessing.
            return m.fail("cannot open " + filename + " for writing: " +
                          std::strerror(errno));
        }
    } else if (!m.f.open(filename, "rb")) {
        return m.fail("cannot open " + filename + " for reading: " +
                      std::strerror(errno));
    }
    m.path = filename;
    m.writable = writable;
    m.slots.clear();
    m.tags.clear();
    m.notes.clear();
    m.freelist.clear();
    m.live_at.clear();
    m.retired.clear();
    m.cuepoints.clear();
    m.info_at = m.tags_at = m.notes_at = m.cues_at = 0;
    m.info_bytes = m.tags_bytes = m.notes_bytes = m.cues_bytes = 0;

    // EBML header, and the DocType that says this is ours. A bundle carries an
    // executable stub in front of it, so the header may start later than 0.
    std::uint64_t ebml_offset = 0;
    std::uint32_t id = 0;
    std::vector<unsigned char> payload;
    std::uint64_t total = 0;
    const bool found_ebml = find_ebml_header(m.f, &ebml_offset) &&
                            read_element(m.f, ebml_offset, &id, &payload, &total, nullptr);

    if (!found_ebml)
        return m.fail_open(filename + " is not an EBML file");
    {
        Cursor c{payload.data(), payload.size(), 0};
        std::uint32_t cid;
        const unsigned char* d;
        std::uint64_t n;
        std::string doctype;
        std::uint64_t read_version = 1;
        std::uint64_t max_id = 4;
        std::uint64_t max_size = 8;
        while (c.element(&cid, &d, &n)) {
            if (cid == kDocType) doctype = get_text(d, n);
            else if (cid == kDocTypeVersion) m.doctype_version = get_uint(d, n);
            else if (cid == kDocTypeReadVer) read_version = get_uint(d, n);
            else if (cid == kEBMLMaxIDLength) max_id = get_uint(d, n);
            else if (cid == kEBMLMaxSizeLen) max_size = get_uint(d, n);
        }
        if (doctype != "pto") return m.fail_open(filename + " is not a PTO file");
        if (read_version > 1)
            return m.fail_open(filename + " needs a newer PTO reader (DocTypeReadVersion "
                          + std::to_string(read_version) + ")");
        if (max_id > 4 || max_size > 8)
            return m.fail_open(filename + " declares EBMLMaxIDLength " +
                          std::to_string(max_id) + " / EBMLMaxSizeLength " +
                          std::to_string(max_size) + ", wider than this reader parses");
    }

    m.ebml_at = ebml_offset;
    std::uint64_t seg_at = ebml_offset + total;
    if (!read_element(m.f, seg_at, &id, nullptr, &total, &m.seg_size_at) ||
        id != kSegment)
        return m.fail_open(filename + " has no Segment");
    m.seg_data = m.seg_size_at + kWideSize;
    m.seg_bytes = total - (m.seg_data - seg_at);

    // Walk the Segment's children. Sizes are in the file, so this needs a seek
    // per element and reads nothing but the small ones.
    struct Child { std::uint64_t at, total; std::uint32_t id; };
    std::vector<Child> children;
    for (std::uint64_t at = m.seg_data; at < m.seg_data + m.seg_bytes; ) {
        std::uint32_t cid;
        std::uint64_t ctotal;
        if (!read_element(m.f, at, &cid, nullptr, &ctotal, nullptr) || ctotal == 0)
            return m.fail_open(filename + " is damaged: an element at " +
                          std::to_string(at) + " could not be read");
        Child c; c.at = at; c.total = ctotal; c.id = cid;
        children.push_back(c);
        at += ctotal;
    }
    // Versions up to 0.4.0 could leave a last element that reaches past the
    // Segment's end.
    m.seen_end = m.seg_data + m.seg_bytes;
    std::uint64_t tail_at = m.seen_end;
    if (!children.empty())
        tail_at = std::max(tail_at, children.back().at + children.back().total);

    // The two indexes, and which of them is the truth.
    int found = 0;
    std::uint64_t best_gen = 0;
    int best = -1;
    std::vector<std::uint64_t> live_uids;
    // Where that index says each object (by uid) and each metadata element (by
    // element id) lies. Several places for one uid are several objects: early
    // files hold such.
    typedef std::map<std::uint64_t, std::vector<std::uint64_t> > Places;
    Places live_objects, live_top;
    bool have_live = false;
    for (std::size_t i = 0; i < children.size() && found < 2; i++) {
        if (children[i].id != kSeekHead) continue;
        m.head_at[found] = children[i].at;
        m.head_total = children[i].total;
        std::uint32_t hid;
        std::uint64_t htotal;
        std::vector<unsigned char> body;
        if (read_element(m.f, children[i].at, &hid, &body, &htotal, nullptr)) {
            m.head_reserve[found] = body.size();
            Cursor c{body.data(), body.size(), 0};
            std::uint32_t cid;
            const unsigned char* d;
            std::uint64_t n;
            std::uint32_t stored = 0;
            bool has_crc = false;
            std::size_t after_crc = 0;
            std::uint64_t gen = 0;
            std::vector<std::uint64_t> uids;
            Places objects_at, top_at;
            while (c.element(&cid, &d, &n)) {
                if (cid == kCRC32 && n == 4) {
                    stored = static_cast<std::uint32_t>(d[0]) |
                             (static_cast<std::uint32_t>(d[1]) << 8) |
                             (static_cast<std::uint32_t>(d[2]) << 16) |
                             (static_cast<std::uint32_t>(d[3]) << 24);
                    has_crc = true;
                    after_crc = c.i;
                } else if (cid == kPtoGeneration) {
                    gen = get_uint(d, n);
                } else if (cid == kSeek) {
                    Cursor s{d, static_cast<std::size_t>(n), 0};
                    std::uint32_t sid;
                    const unsigned char* sd;
                    std::uint64_t sn;
                    std::uint64_t uid = 0, target = 0, position = 0;
                    bool placed = false;
                    while (s.element(&sid, &sd, &sn)) {
                        if (sid == kPtoSeekUID) uid = get_uint(sd, sn);
                        else if (sid == kSeekID) target = get_uint(sd, sn);
                        else if (sid == kSeekPosition) { position = get_uint(sd, sn); placed = true; }
                    }
                    if (uid != 0) uids.push_back(uid);
                    if (placed) (uid != 0 ? objects_at[uid] : top_at[target]).push_back(m.seg_data + position);
                }
            }
            // Everything after the CRC element, padding included: that is what
            // "all sibling data except itself" means, and what a generic EBML
            // tool will compute.
            const std::size_t body_end = body.size();
            if (has_crc && body_end >= after_crc) {
                const std::uint32_t got = crc32_ebml(body.data() + after_crc,
                                                     body_end - after_crc);
                if (got == stored && (best < 0 || gen > best_gen)) {
                    best = found;
                    best_gen = gen;
                    live_uids = uids;
                    live_objects.swap(objects_at);
                    live_top.swap(top_at);
                    have_live = true;
                }
            }
        }
        found++;
    }
    if (found == 0) return m.fail_open(filename + " has no index");
    // One SeekHead and no generation is an append-only writer's file (an
    // earlier writer, or any plain EBML muxer). Everything in it is live and it reads like any
    // other -- but committing needs the second, spare index that create() lays
    // down, and this file has nowhere to put one. compact() is the way to a
    // file that can be edited; it works from a read-only handle and keeps uids.
    if (found < 2 && writable)
        return m.fail_open(filename + " has a single index (written by an append-only writer); "
                           "open it read-only, or compact() it to a new file to edit it");
    m.head_count = found;
    m.live = best < 0 ? 0 : best;
    m.generation = best_gen;

    // A session that died between writing and committing, or between committing
    // and freeing, leaves an element twice. The one at the place the index
    // gives is the one that counts -- if there is one: an index may be of a
    // writer that counted differently.
    std::set<std::uint64_t> starts;
    for (std::size_t i = 0; i < children.size(); i++) starts.insert(children[i].at);
    std::set<std::uint64_t> named;   // the places the live index gives
    for (const auto& o : live_objects) named.insert(o.second.begin(), o.second.end());
    // Info, Tags, notes or cues that the index does not name were never
    // committed. An index that names objects and none of these is not ours.
    const bool names_top = have_live && (!live_top.empty() || live_uids.empty());
    const auto superseded = [&starts](const Places& where, std::uint64_t key, std::uint64_t at) {
        const Places::const_iterator w = where.find(key);
        if (w == where.end()) return false;
        bool there = false;
        for (std::uint64_t place : w->second) {
            if (place == at) return false;
            there = there || starts.count(place) != 0;
        }
        return there;
    };

    // Everything the live index does not vouch for is space to reuse: a
    // half-finished write from a session that died leaves valid elements that
    // were never committed. The next commit makes them Voids.
    for (std::size_t i = 0; i < children.size(); i++) {
        const Child& c = children[i];
        if (c.id == kSeekHead) continue;
        if ((c.id == kInfo || c.id == kTags || c.id == kPtoAnnotations || c.id == kCues) &&
            (superseded(live_top, c.id, c.at) || (names_top && live_top.count(c.id) == 0))) {
            m.retired.push_back(std::make_pair(c.at, c.total));
            continue;
        }
        if (half_freed(c.id)) { m.retired.push_back(std::make_pair(c.at, c.total)); continue; }
        if (c.id == kVoid) { m.freelist.push_back(std::make_pair(c.at, c.total)); continue; }

        std::uint32_t cid;
        std::vector<unsigned char> body;
        std::uint64_t ctotal, size_at;
        if (c.id == kAttachments) {
            // Walked element by element from the file: the small header fields
            // are read, a payload is only located. Reading the element whole
            // would read every object in the container just to open it.
            std::uint64_t atts_payload_at = 0, atts_n = 0;
            if (!read_element_head(m.f, c.at, &cid, &atts_payload_at, &atts_n, &size_at)) continue;
            // This writer puts one AttachedFile in each Attachments element, so
            // the element is the unit that is moved and freed. An append-only
            // writer puts every object in one Attachments; those read like any
            // other, but nothing can be done to one in place without touching
            // its neighbours, so they are marked `shared` and update() and
            // remove() refuse them.
            std::vector<Impl::Slot> found_here;
            bool damaged = false;
            for (std::uint64_t at = atts_payload_at; at < atts_payload_at + atts_n && !damaged;) {
                std::uint32_t aid;
                std::uint64_t att_payload_at, an, att_size_at;
                if (!read_element_head(m.f, at, &aid, &att_payload_at, &an, &att_size_at)) {
                    damaged = true;
                    break;
                }
                const std::uint64_t next = att_payload_at + an;
                if (aid != kAttachedFile) { at = next; continue; }   // Void padding, or something newer
                Impl::Slot s;
                s.elem_at = c.at;
                s.elem_bytes = c.total;
                s.seg_size_at = size_at;
                s.att_size_at = att_size_at;
                std::vector<unsigned char> field;
                for (std::uint64_t fat = att_payload_at; fat < next;) {
                    std::uint32_t fid;
                    std::uint64_t fpay, fn, fsize_at;
                    if (!read_element_head(m.f, fat, &fid, &fpay, &fn, &fsize_at)) {
                        damaged = true;
                        break;
                    }
                    fat = fpay + fn;
                    if (fid == kFileData) {
                        s.meta.offset = fpay;
                        s.meta.size = fn;
                        s.data_size_at = fsize_at;
                        continue;
                    }
                    // the fields this reader knows are small; anything large is
                    // something newer, and skipped unread
                    if (fn > (1u << 20)) continue;
                    field.resize(static_cast<std::size_t>(fn));
                    if (fn != 0 && (!m.f.seek(fpay) || !m.f.read(field.data(), field.size()))) {
                        damaged = true;
                        break;
                    }
                    const unsigned char* fd = field.data();
                    switch (fid) {
                        case kFileUID: s.meta.uid = get_uint(fd, fn); break;
                        case kPtoKind: s.meta.kind = get_text(fd, fn); break;
                        case kPtoEncoding: s.meta.encoding = get_text(fd, fn); break;
                        case kFileName: s.meta.name = get_text(fd, fn); break;
                        case kFileMedia: s.meta.media_type = get_text(fd, fn); break;
                        case kFileDescr: s.meta.description = get_text(fd, fn); break;
                        case kPtoRowCount:
                            s.meta.rows = get_uint(fd, fn);
                            // Patchable in place only at the full width this writer
                            // uses; a packed count from an older file stays as-is.
                            if (fn == 8) s.rows_at = fpay;
                            break;
                        case kPtoRawSize:
                            s.meta.raw_size = get_uint(fd, fn);
                            if (fn == 8) s.raw_size_at = fpay;
                            break;
                        default: break;
                    }
                }
                at = next;
                if (damaged) break;
                const bool committed =
                        !have_live ||
                        std::find(live_uids.begin(), live_uids.end(), s.meta.uid) !=
                                live_uids.end();
                if (s.meta.uid == 0 || !committed) continue;
                if (superseded(live_objects, s.meta.uid, c.at)) continue;
                found_here.push_back(s);
            }
            if (damaged) {
                // Cut off by a session that died, if the index does not name
                // it: earlier versions wrote the header before the rest.
                if (have_live && named.count(c.at) == 0)
                    m.retired.push_back(std::make_pair(c.at, c.total));
                continue;
            }
            if (found_here.empty()) {
                // Nothing live in it: a half-finished write from a session that
                // died, or an object that was removed. Space to reuse.
                m.retired.push_back(std::make_pair(c.at, c.total));
                continue;
            }
            if (found_here.size() > 1)
                for (Impl::Slot& s : found_here) s.shared = true;
            for (const Impl::Slot& s : found_here) m.slots.push_back(s);
            continue;
        }

        if (!read_element(m.f, c.at, &cid, &body, &ctotal, nullptr)) continue;
        Cursor in{body.data(), body.size(), 0};
        std::uint32_t eid;
        const unsigned char* ed;
        std::uint64_t en;
        if (c.id == kPtoBanner) {
            m.banner = get_text(body.data(), body.size());
        } else if (c.id == kInfo) {
            m.info_at = c.at; m.info_bytes = c.total;
            while (in.element(&eid, &ed, &en)) {
                if (eid == kSegmentUUID) m.uuid.assign(ed, ed + en);
                else if (eid == kTitle) m.title = get_text(ed, en);
                else if (eid == kMuxingApp) m.muxing_app = get_text(ed, en);
                else if (eid == kWritingApp) m.writing_app = get_text(ed, en);
                else if (eid == kDateUTC) m.created = get_int(ed, en);
            }
        } else if (c.id == kTags) {
            m.tags_at = c.at; m.tags_bytes = c.total;
            while (in.element(&eid, &ed, &en)) {
                if (eid != kTag) continue;
                PtoTag t;
                Cursor tc{ed, static_cast<std::size_t>(en), 0};
                std::uint32_t xid;
                const unsigned char* xd;
                std::uint64_t xn;
                while (tc.element(&xid, &xd, &xn)) {
                    if (xid == kTargets) {
                        Cursor g{xd, static_cast<std::size_t>(xn), 0};
                        std::uint32_t gid;
                        const unsigned char* gd;
                        std::uint64_t gn;
                        while (g.element(&gid, &gd, &gn))
                            if (gid == kTagAttachUID) t.target = get_uint(gd, gn);
                    } else if (xid == kSimpleTag) {
                        Cursor g{xd, static_cast<std::size_t>(xn), 0};
                        std::uint32_t gid;
                        const unsigned char* gd;
                        std::uint64_t gn;
                        while (g.element(&gid, &gd, &gn)) {
                            switch (gid) {
                                case kTagName: t.name = get_text(gd, gn); break;
                                case kPtoTagIndex: t.index = static_cast<int>(get_int(gd, gn)); break;
                                case kPtoTagSrcType: t.source_type =
                                        static_cast<std::uint32_t>(get_uint(gd, gn)); break;
                                case kPtoTagUInt: t.type = PtoType::UInt; t.u = get_uint(gd, gn); break;
                                case kPtoTagInt: t.type = PtoType::Int; t.i = get_int(gd, gn); break;
                                case kPtoTagFloat: t.type = PtoType::Float; t.d = get_float(gd, gn); break;
                                case kPtoTagDate: t.type = PtoType::Date; t.i = get_int(gd, gn); break;
                                case kTagString: t.type = PtoType::Text; t.text = get_text(gd, gn); break;
                                case kTagBinary: t.type = PtoType::Bytes;
                                                 t.bytes.assign(gd, gd + gn); break;
                                case kPtoTagUID: t.type = PtoType::UID; t.u = get_uint(gd, gn); break;
                                case kPtoTagUIDs: t.type = PtoType::UIDs;
                                    for (std::uint64_t k = 0; k + 8 <= gn; k += 8)
                                        t.uids.push_back(get_uint(gd + k, 8));
                                    break;
                                case kPtoTagFloats: t.type = PtoType::Floats;
                                    for (std::uint64_t k = 0; k + 8 <= gn; k += 8)
                                        t.floats.push_back(get_float(gd + k, 8));
                                    break;
                                case kPtoTagInts: t.type = PtoType::Ints;
                                    for (std::uint64_t k = 0; k + 8 <= gn; k += 8)
                                        t.ints.push_back(get_int(gd + k, 8));
                                    break;
                                default: break;
                            }
                        }
                    }
                }
                m.tags.push_back(t);
            }
        } else if (c.id == kPtoAnnotations) {
            m.notes_at = c.at; m.notes_bytes = c.total;
            while (in.element(&eid, &ed, &en)) {
                if (eid != kPtoAnnotation) continue;
                PtoAnnotation a;
                Cursor ac{ed, static_cast<std::size_t>(en), 0};
                std::uint32_t xid;
                const unsigned char* xd;
                std::uint64_t xn;
                while (ac.element(&xid, &xd, &xn)) {
                    switch (xid) {
                        case kPtoAnnTarget: a.target = get_uint(xd, xn); break;
                        case kPtoAnnFirstRow: a.first_row = get_uint(xd, xn); break;
                        case kPtoAnnLastRow: a.last_row = get_uint(xd, xn); break;
                        case kPtoAnnText: a.text = get_text(xd, xn); break;
                        case kPtoAnnAuthor: a.author = get_text(xd, xn); break;
                        case kPtoAnnDate: a.when = get_int(xd, xn); break;
                        default: break;
                    }
                }
                m.notes.push_back(a);
            }
        } else if (c.id == kCues) {
            m.cues_at = c.at; m.cues_bytes = c.total;
            while (in.element(&eid, &ed, &en)) {
                if (eid != kCuePoint) continue;
                Impl::CueEntry e;
                e.uid = 0;
                Cursor cc{ed, static_cast<std::size_t>(en), 0};
                std::uint32_t xid;
                const unsigned char* xd;
                std::uint64_t xn;
                while (cc.element(&xid, &xd, &xn)) {
                    switch (xid) {
                        case kPtoCueUID: e.uid = get_uint(xd, xn); break;
                        case kPtoCueEvent: e.cue.event = get_uint(xd, xn); break;
                        case kPtoCueOffset: e.cue.offset = get_uint(xd, xn); break;
                        case kPtoCueTime: e.cue.time = get_uint(xd, xn); break;
                        default: break;
                    }
                }
                if (e.uid != 0) m.cuepoints.push_back(e);
            }
        } else {
            // Something a newer writer put here. Left where it is, untouched.
        }
    }

    // Anything past the end of the Segment is an abandoned write -- a session
    // that added an object and died before the commit that would have claimed
    // the bytes. They are reclaimed here rather than left to grow the file
    // forever, which needs the space to become a Void that the next walk can
    // step over.
    if (writable) {
        // A Void takes two octets: one alone gets a second.
        std::uint64_t stray = std::max(m.f.length(), tail_at) - tail_at;
        if (stray != 0 && stray < kMinVoid) stray = kMinVoid;
        if (tail_at + stray != m.seen_end && m.write_void(tail_at, stray)) {
            m.seg_bytes = tail_at + stray - m.seg_data;
            if (stray != 0) m.freelist.push_back(std::make_pair(tail_at, stray));
            if (!m.patch_segment_size()) return m.fail_open("write failed");
        }
    }

    m.whole = m.slots.size() >= live_uids.size();
    for (const auto& top : live_top)
        for (std::uint64_t place : top.second) m.whole = m.whole && starts.count(place) != 0;

    // The walk above goes by position, but an object may lie in space that an
    // earlier one gave up. The index lists the objects in write order.
    if (have_live) {
        std::map<std::uint64_t, std::size_t> rank;
        for (std::size_t i = 0; i < live_uids.size(); i++) rank.emplace(live_uids[i], i);
        std::stable_sort(m.slots.begin(), m.slots.end(),
                         [&rank](const Impl::Slot& x, const Impl::Slot& y) {
                             return rank.at(x.meta.uid) < rank.at(y.meta.uid);
                         });
    }

    // A Void immediately after an object is that object's room to grow.
    for (std::size_t i = 0; i < m.slots.size(); i++) {
        Impl::Slot& s = m.slots[i];
        const std::uint64_t after = s.elem_at + s.elem_bytes;
        for (std::size_t k = 0; k < m.freelist.size(); k++) {
            if (m.freelist[k].first != after) continue;
            s.slack_at = after;
            s.slack_bytes = m.freelist[k].second;
            m.freelist.erase(m.freelist.begin() + k);
            break;
        }
        s.meta.capacity = s.meta.size + s.slack_bytes;
    }
    m.coalesce();
    m.note_live();
    m.dirty = false;
    return true;
}

// --- objects -------------------------------------------------------------------

int File::n_objects() const { return static_cast<int>(p_->slots.size()); }

std::vector<PtoObject> File::objects() const {
    std::vector<PtoObject> out;
    out.reserve(p_->slots.size());
    for (std::size_t i = 0; i < p_->slots.size(); i++) out.push_back(p_->slots[i].meta);
    return out;
}

bool File::has(std::uint64_t uid) const { return p_->find(uid) != nullptr; }

PtoObject File::object(std::uint64_t uid) const {
    const Impl::Slot* s = p_->find(uid);
    if (s == nullptr) throw std::invalid_argument("no object with that uid");
    return s->meta;
}

std::uint64_t File::find(const std::string& name) const {
    // Backwards: slots are in write order, and the newest match is the answer.
    // Reading forwards -- which this did -- returns the stalest object with the
    // name, and does it to whoever reached for the most obvious call.
    for (std::size_t i = p_->slots.size(); i-- > 0; )
        if (p_->slots[i].meta.name == name) return p_->slots[i].meta.uid;
    return 0;
}

std::vector<std::uint64_t> File::find_all(const std::string& name) const {
    std::vector<std::uint64_t> out;
    for (std::size_t i = 0; i < p_->slots.size(); i++)
        if (p_->slots[i].meta.name == name) out.push_back(p_->slots[i].meta.uid);
    return out;
}

std::uint64_t File::add(const std::string& kind, const std::string& encoding,
                           const std::string& name, const unsigned char* data,
                           std::size_t n, std::uint64_t reserve) {
    return p_->emit_object(kind, encoding, name, n, reserve,
                           [data, n](FileHandle& f) { return f.write(data, n); });
}


std::uint64_t File::add_file(const std::string& kind, const std::string& encoding,
                                const std::string& name, const std::string& path,
                                std::uint64_t reserve) {
    return p_->add_path(kind, encoding, name, std::string(), path, reserve);
}

std::uint64_t File::attach(const std::string& path, const std::string& name,
                              const std::string& kind, const std::string& encoding,
                              const std::string& media_type) {
    const PtoFileType t = classify(path);
    std::string label = name;
    if (label.empty()) {
        // The filename, not the path it was found at: a container is not a copy
        // of somebody's directory layout. pto_bundle_files overrides this when
        // it walks a directory, where the layout is the point.
        label = detail::fs::u8path(path).filename().string();
    }
    return p_->add_path(kind.empty() ? t.kind : kind,
                        encoding.empty() ? t.encoding : encoding, label,
                        media_type.empty() ? t.media_type : media_type, path, 0);
}


bool File::update(std::uint64_t uid, const unsigned char* data, std::size_t n) {
    Impl& m = *p_;
    m.err.clear();
    if (!m.writable) return m.fail("opened read-only");
    Impl::Slot* s = m.find(uid);
    if (s == nullptr) return m.fail("no object with that uid");
    if (s->shared)
        return m.fail("object shares its Attachments element with others; compact() to a new file first");
    // Whatever the old cues pointed at is about to stop being there.
    m.drop_cues(uid);

    // Patching a size where it lies only works if it was written wide enough to
    // hold a bigger number. A file from a writer that packed its sizes tightly
    // takes the relocating path rather than a corrupted one.
    // The same for a header that crosses a block, \see kWriteBlock: this writer lays
    // down none.
    const std::uint64_t head_bytes = s->meta.offset - s->seg_size_at;
    const std::uint64_t was_end = s->meta.offset + s->meta.size;
    const bool patchable =
            (s->meta.offset - s->data_size_at) == static_cast<std::uint64_t>(kWideSize) &&
            was_end == s->elem_at + s->elem_bytes && left_in_block(s->seg_size_at) >= head_bytes;
    const std::uint64_t room = patchable ? s->meta.size + s->slack_bytes : 0;
    const std::uint64_t left = room >= n ? room - n : 0;
    if (n <= room && (left == 0 || left >= kMinVoid)) {
        std::vector<unsigned char> head(static_cast<std::size_t>(head_bytes));
        if (!m.f.seek(s->seg_size_at) || !m.f.read(head.data(), head.size()))
            return m.fail("could not read the object's header");
        // The three sizes for a payload of `size` octets, in one write with
        // what lies between them.
        const auto resize = [&](std::uint64_t size) {
            const auto put = [&head, s](std::uint64_t at, std::uint64_t v) {
                Buf b;
                b.put_size(v, kWideSize);
                std::copy(b.b.begin(), b.b.end(), head.begin() + static_cast<std::ptrdiff_t>(at - s->seg_size_at));
            };
            const std::uint64_t att_payload = (s->meta.offset - (s->att_size_at + kWideSize)) + size;
            put(s->seg_size_at, id_octets(kAttachedFile) + kWideSize + att_payload);
            put(s->att_size_at, att_payload);
            put(s->data_size_at, size);
            return m.f.at(s->seg_size_at, head.data(), head.size());
        };
        // The file can be walked in between, \see Impl::hole_start: the header
        // of the Void that will follow is written first, inside the old payload
        // or the old Void. Where it would hit the header of the old Void, the
        // payload takes all the room for that moment.
        const std::uint64_t end = s->meta.offset + n;
        if (n != s->meta.size) {
            Buf gap;
            if (left != 0 && !m.put_void(gap, left, false)) return false;
            const bool touches = s->slack_bytes != 0 && end < was_end + kVoidHeader &&
                                 was_end < end + gap.b.size();
            if ((touches && !resize(room)) || !m.f.at(end, gap.b.data(), gap.b.size()) || !resize(n) ||
                (left != 0 && !(m.f.seek(end + gap.b.size()) && m.write_zeros(left - gap.b.size()))))
                return m.fail("write failed");
        }
        if (!m.f.at(s->meta.offset, data, n)) return m.fail("write failed");

        s->elem_bytes = end - s->elem_at;
        s->meta.size = n;
        s->slack_at = left ? s->elem_at + s->elem_bytes : 0;
        s->slack_bytes = left;
        m.dirty = true;
        return true;
    }

    // Too big for the hole it is in: write it somewhere else and let the old
    // space go. The uid survives, the offset does not.
    const PtoObject old = s->meta;
    const std::uint64_t old_at = s->elem_at;
    const std::uint64_t old_bytes = s->elem_bytes + s->slack_bytes;
    const std::uint64_t keep_uid = old.uid;

    for (std::size_t i = 0; i < m.slots.size(); i++)
        if (m.slots[i].meta.uid == uid) { m.slots.erase(m.slots.begin() + i); break; }
    m.release(old_at, old_bytes);

    const std::uint64_t made = m.emit_object(
            old.kind, old.encoding, old.name, n, n / 8 + 64,
            [data, n](FileHandle& f) { return f.write(data, n); },
            old.media_type, old.rows, old.raw_size);
    if (made == 0) return false;
    Impl::Slot* fresh = m.find(made);
    fresh->meta.uid = keep_uid;
    fresh->meta.description = old.description;
    // The uid is inside the element, so it has to be rewritten there too.
    Buf u;
    u.uint_elem_fixed(kFileUID, keep_uid, kUidOctets);
    const std::uint64_t uid_at = fresh->att_size_at + kWideSize;
    if (!m.f.at(uid_at, u.b.data(), u.b.size())) return m.fail("write failed");
    m.dirty = true;
    return true;
}

bool File::remove(std::uint64_t uid) {
    Impl& m = *p_;
    m.err.clear();
    if (!m.writable) return m.fail("opened read-only");
    for (std::size_t i = 0; i < m.slots.size(); i++) {
        if (m.slots[i].meta.uid != uid) continue;
        if (m.slots[i].shared)
            return m.fail("object shares its Attachments element with others; compact() to a new file first");
        m.release(m.slots[i].elem_at, m.slots[i].elem_bytes + m.slots[i].slack_bytes);
        m.slots.erase(m.slots.begin() + i);
        m.drop_cues(uid);
        m.dirty = true;
        return true;
    }
    return m.fail("no object with that uid");
}

namespace {
// Defined with the file links below: the file an object of size zero reads.
std::string link_or_external(const File& f, std::uint64_t uid, std::string* why);
}  // namespace

std::vector<unsigned char> File::read_stored(std::uint64_t uid) const {
    const Impl::Slot* s = p_->find(uid);
    if (s == nullptr) throw std::runtime_error("no object with that uid");
    if (s->meta.size == 0) {
        std::string why;
        std::string sc = link_or_external(*this, uid, &why);
        if (sc.empty() && !why.empty()) throw std::runtime_error(why);
        if (!sc.empty() && detail::fs::exists(sc)) {
            FileHandle in;
            if (!in.open(sc, "rb"))
                throw std::runtime_error("cannot open sidecar " + sc);
            std::uintmax_t sz = detail::fs::file_size(sc);
            std::vector<unsigned char> out(sz);
            if (sz > 0 && !in.read(out.data(), sz))
                throw std::runtime_error("could not read sidecar " + sc);
            return out;
        }
    }
    std::vector<unsigned char> out(static_cast<std::size_t>(s->meta.size));
    if (!out.empty()) {
        p_->f.flush();
        if (!p_->f.seek(s->meta.offset) || !p_->f.read(out.data(), out.size()))
            throw std::runtime_error("could not read the payload of " +
                                     std::to_string(uid));
    }
    return out;
}

std::vector<unsigned char> File::read(std::uint64_t uid) const {
    const Impl::Slot* s = p_->find(uid);
    if (s == nullptr) throw std::runtime_error("no object with that uid");
    const Encoding enc = split_encoding(s->meta.encoding);
    std::vector<unsigned char> stored = read_stored(uid);
    if (enc.codec.empty() || stored.empty()) return stored;
    if (!can_decompress(enc.codec))
        throw std::runtime_error("object " + std::to_string(uid) + " is encoded '" +
                                 s->meta.encoding + "' and no " + enc.codec +
                                 " decoder is available");
    std::vector<unsigned char> out;
    if (!decompress_bytes(enc.codec, stored.data(), stored.size(),
                          static_cast<std::size_t>(s->meta.raw_size), out))
        throw std::runtime_error("the " + enc.codec + " stream of object " +
                                 std::to_string(uid) + " is corrupt");
    return out;
}

std::uint64_t File::add_coded(const std::string& kind, const std::string& inner_encoding,
                              const std::string& codec, const std::string& name,
                              const unsigned char* data, std::size_t n,
                              int level, std::uint64_t reserve) {
    Impl& m = *p_;
    m.err.clear();
    if (codec.empty() || codec.find('+') != std::string::npos) { m.fail("a codec name is needed"); return 0; }
    if (!can_compress(codec)) { m.fail("no " + codec + " encoder is available"); return 0; }
    std::vector<unsigned char> packed;
    if (!compress_bytes(codec, data, n, level, packed)) { m.fail(codec + " could not compress the payload"); return 0; }
    const std::string encoding = inner_encoding + "+" + codec;
    const unsigned char* pd = packed.data();
    const std::size_t pn = packed.size();
    return m.emit_object(kind, encoding, name, pn, reserve,
                         [pd, pn](FileHandle& f) { return f.write(pd, pn); },
                         std::string(), 0, n);
}

bool File::update_coded(std::uint64_t uid, const unsigned char* data, std::size_t n,
                        int level) {
    Impl& m = *p_;
    m.err.clear();
    Impl::Slot* s = m.find(uid);
    if (s == nullptr) return m.fail("no object with that uid");
    const Encoding enc = split_encoding(s->meta.encoding);
    if (enc.codec.empty()) return m.fail("object " + std::to_string(uid) + " is not coded; use update()");
    if (!can_compress(enc.codec)) return m.fail("no " + enc.codec + " encoder is available");
    std::vector<unsigned char> packed;
    if (!compress_bytes(enc.codec, data, n, level, packed))
        return m.fail(enc.codec + " could not compress the payload");
    // Set before the call so a relocating update writes it into the fresh
    // header, and patched after so an in-place update corrects the old one.
    s->meta.raw_size = n;
    if (!update(uid, packed.data(), packed.size())) return false;
    s = m.find(uid);
    if (s == nullptr) return m.fail("object lost during update");
    s->meta.raw_size = n;
    if (s->raw_size_at != 0) {
        Buf r;
        r.be(n, 8);
        if (!m.f.at(s->raw_size_at, r.b.data(), r.b.size())) return m.fail("write failed");
    }
    return true;
}

std::size_t File::read_at(std::uint64_t uid, std::uint64_t at,
                             void* into, std::size_t n) const {
    Impl& m = *p_;
    const Impl::Slot* s = m.find(uid);
    if (s == nullptr || n == 0) return 0;
    if (s->meta.size == 0) {
        std::string sc = link_or_external(*this, uid, nullptr);
        if (!sc.empty() && detail::fs::exists(sc)) {
            std::uintmax_t sz = detail::fs::file_size(sc);
            if (at >= sz) return 0;
            std::uintmax_t left = sz - at;
            std::size_t take = n < left ? n : static_cast<std::size_t>(left);
            FileHandle in;
            if (!in.open(sc, "rb")) return 0;
            if (!in.seek(at) || !in.read(into, take)) return 0;
            return take;
        }
        return 0;
    }
    if (at >= s->meta.size) return 0;
    // Short at the end rather than an error, because that is what a read of a
    // file does and a payload is a file that happens to live inside another.
    const std::uint64_t left = s->meta.size - at;
    const std::size_t take = n < left ? n : static_cast<std::size_t>(left);
    m.f.flush();
    if (!m.f.seek(s->meta.offset + at) || !m.f.read(into, take)) return 0;
    return take;
}


bool File::stream(std::uint64_t uid,
                     const std::function<bool(const void*, std::size_t)>& sink) const {
    Impl& m = *p_;
    m.err.clear();
    const Impl::Slot* s = m.find(uid);
    if (s == nullptr) return m.fail("no object with that uid");
    // A coded payload is decoded whole and then handed over in blocks: the
    // codecs are whole-buffer, and a consumer of `stream` wants the bytes the
    // object was added with, not the stream they travel as.
    if (!split_encoding(s->meta.encoding).codec.empty() && s->meta.size != 0) {
        std::vector<unsigned char> whole;
        try { whole = read(uid); } catch (const std::exception& e) { return m.fail(e.what()); }
        const std::size_t block = 1u << 20;
        for (std::size_t at = 0; at < whole.size(); at += block) {
            const std::size_t take = whole.size() - at < block ? whole.size() - at : block;
            if (!sink(whole.data() + at, take)) return false;
        }
        return true;
    }
    return stream_stored(uid, sink);
}

bool File::stream_stored(std::uint64_t uid,
                            const std::function<bool(const void*, std::size_t)>& sink) const {
    Impl& m = *p_;
    m.err.clear();
    const Impl::Slot* s = m.find(uid);
    if (s == nullptr) return m.fail("no object with that uid");

    if (s->meta.size == 0) {
        std::string why;
        std::string sc = link_or_external(*this, uid, &why);
        if (sc.empty() && !why.empty()) return m.fail(why);
        if (!sc.empty() && detail::fs::exists(sc)) {
            FileHandle in;
            if (!in.open(sc, "rb")) return m.fail("cannot open sidecar " + sc);
            std::vector<unsigned char> chunk(1u << 20);
            std::uintmax_t left = detail::fs::file_size(sc);
            while (left > 0) {
                const std::size_t take = static_cast<std::size_t>(left < chunk.size() ? left : chunk.size());
                if (!in.read(chunk.data(), take)) return m.fail("could not read sidecar " + sc);
                if (!sink(chunk.data(), take)) return false;
                left -= take;
            }
            return true;
        }
    }

    m.f.flush();
    if (!m.f.seek(s->meta.offset)) return m.fail("cannot reach the payload");

    // In blocks, so an eight-gigabyte stream costs a megabyte of memory
    // whatever the sink does with it.
    std::vector<unsigned char> chunk(1u << 20);
    std::uint64_t left = s->meta.size;
    while (left > 0) {
        const std::size_t take =
                static_cast<std::size_t>(left < chunk.size() ? left : chunk.size());
        if (!m.f.read(chunk.data(), take))
            return m.fail("could not read the payload of " + std::to_string(uid));
        if (!sink(chunk.data(), take)) return false;
        left -= take;
    }
    return true;
}

std::vector<unsigned char> File::read(std::uint64_t uid, std::uint64_t at,
                                         std::size_t n) const {
    if (p_->find(uid) == nullptr) throw std::runtime_error("no object with that uid");
    std::vector<unsigned char> out(n);
    out.resize(read_at(uid, at, out.empty() ? nullptr : out.data(), n));
    return out;
}

bool File::extract(std::uint64_t uid, const std::string& filename) const {
    Impl& m = *p_;
    m.err.clear();
    if (m.find(uid) == nullptr) return m.fail("no object with that uid");

    const Impl::Slot* s = m.find(uid);
    if (s != nullptr && s->meta.size == 0) {
        std::string why;
        std::string sc = link_or_external(*this, uid, &why);
        if (sc.empty() && !why.empty()) return m.fail(why);
        if (!sc.empty() && detail::fs::exists(sc)) {
            std::error_code ec;
            detail::fs::path src(sc);
            detail::fs::path dst(filename);
            if (detail::fs::equivalent(src, dst, ec)) return true;
            detail::fs::copy_file(src, dst, detail::fs::copy_options::overwrite_existing, ec);
            if (ec) return m.fail("cannot copy sidecar " + sc + " to " + filename + ": " + ec.message());
            return true;
        }
    }

    FileHandle out;
    if (!out.open(filename, "wb")) return m.fail("cannot create " + filename);
    return stream(uid, [&](const void* block, std::size_t n) {
        if (out.write(block, n)) return true;
        return m.fail("could not copy the payload of " + std::to_string(uid));
    });
}

std::vector<std::string> File::disassemble(
        const std::string& directory,
        const std::function<void(const std::string&)>& on_written) const {
    std::vector<std::string> written;
    std::vector<std::string> used;
    p_->err.clear();
    const std::string sep = directory.empty() ? "" : "/";

    // Every name is checked BEFORE anything is written. The writer refuses
    // such a name, so reaching one here means the container came from
    // somewhere else -- which is the case that matters, since a .pto is passed
    // between people and this is what a recipient runs on one.
    //
    // The pre-pass is the point rather than an optimisation: checking inside
    // the loop would refuse the hostile object correctly and still leave the
    // objects before it on disk, so a caller who saw the failure would find a
    // directory that is neither empty nor complete.
    for (std::size_t i = 0; i < p_->slots.size(); i++) {
        const PtoObject& o = p_->slots[i].meta;
        if (o.name.empty()) continue;   // disassemble falls back to the uid
        std::string why;
        if (!name_is_a_safe_relative_path(o.name, &why)) {
            p_->fail("object " + std::to_string(o.uid) + " is named \"" + o.name +
                     "\", which " + why + "; it would be written outside " +
                     directory + ", so nothing was disassembled");
            return std::vector<std::string>();
        }
    }

    for (std::size_t i = 0; i < p_->slots.size(); i++) {
        const PtoObject& o = p_->slots[i].meta;
        std::string name = o.name;
        if (name.empty()) name = std::to_string(o.uid);

        // A name is a label, and two objects may share one. The first keeps it.
        if (std::find(used.begin(), used.end(), name) != used.end())
            name = std::to_string(o.uid) + "-" + name;
        used.push_back(name);
        const std::string path = directory + sep + name;

        std::error_code ec;
        detail::fs::path p(path);
        auto parent = p.parent_path();
        if (!parent.empty()) {
            detail::fs::create_directories(parent, ec);
        }

        if (!extract(o.uid, path)) return std::vector<std::string>();
        written.push_back(path);
        if (on_written) on_written(path);
    }
    return written;
}

// --- metadata ---------------------------------------------------------------------

std::string File::title() const { return p_->title; }
void File::set_title(const std::string& s) { p_->title = s; p_->dirty = true; }
std::string File::writing_app() const { return p_->writing_app; }
std::string File::banner() const { return p_->banner; }
void File::set_writing_app(const std::string& s) {
    p_->writing_app = s; p_->dirty = true;
}
std::vector<unsigned char> File::uuid() const { return p_->uuid; }
std::uint64_t File::generation() const { return p_->generation; }
std::uint64_t File::doctype_version() const { return p_->doctype_version; }

std::vector<PtoTag> File::tags() const { return p_->tags; }

std::vector<PtoTag> File::tags_for(std::uint64_t uid) const {
    std::vector<PtoTag> out;
    for (std::size_t i = 0; i < p_->tags.size(); i++)
        if (p_->tags[i].target == uid) out.push_back(p_->tags[i]);
    return out;
}

namespace {
bool tag_equal(const PtoTag& a, const PtoTag& b) {
    return a.name == b.name && a.type == b.type && a.target == b.target &&
           a.index == b.index && a.source_type == b.source_type &&
           a.u == b.u && a.i == b.i && a.d == b.d && a.text == b.text &&
           a.bytes == b.bytes && a.floats == b.floats && a.ints == b.ints &&
           a.uids == b.uids;
}
} // anonymous namespace

void File::add_tag(const PtoTag& tag) {
    for (const PtoTag& t : p_->tags)
        if (tag_equal(t, tag)) return;
    p_->tags.push_back(tag);
    p_->dirty = true;
}
void File::set_tag(const PtoTag& tag) {
    std::vector<PtoTag>& ts = p_->tags;
    ts.erase(std::remove_if(ts.begin(), ts.end(), [&](const PtoTag& t) {
                 return t.target == tag.target && t.name == tag.name &&
                        t.index == tag.index;
             }),
             ts.end());
    ts.push_back(tag);
    p_->dirty = true;
}
void File::set_tags(const std::vector<PtoTag>& tags) {
    p_->tags = tags; p_->dirty = true;
}
void File::clear_tags() { p_->tags.clear(); p_->dirty = true; }
void File::clear_tags(std::uint64_t target, const std::string& name) {
    std::vector<PtoTag>& ts = p_->tags;
    const std::size_t before = ts.size();
    ts.erase(std::remove_if(ts.begin(), ts.end(), [&](const PtoTag& t) {
                 return t.target == target && t.name == name;
             }),
             ts.end());
    if (ts.size() != before) p_->dirty = true;
}

std::vector<PtoAnnotation> File::annotations() const { return p_->notes; }
void File::add_annotation(const PtoAnnotation& note) {
    p_->notes.push_back(note); p_->dirty = true;
}
void File::clear_annotations() { p_->notes.clear(); p_->dirty = true; }

std::vector<PtoCue> File::cues(std::uint64_t uid) const {
    std::vector<PtoCue> out;
    for (std::size_t i = 0; i < p_->cuepoints.size(); i++)
        if (p_->cuepoints[i].uid == uid) out.push_back(p_->cuepoints[i].cue);
    std::sort(out.begin(), out.end(),
              [](const PtoCue& a, const PtoCue& b) { return a.event < b.event; });
    return out;
}

void File::clear_cues(std::uint64_t uid) { p_->drop_cues(uid); }

void File::set_cues(std::uint64_t uid, const std::vector<PtoCue>& cues) {
    Impl& m = *p_;
    m.drop_cues(uid);
    for (const PtoCue& c : cues) m.cuepoints.push_back(Impl::CueEntry{uid, c});
    m.dirty = true;
}

void File::flush() const { const_cast<FileHandle&>(p_->f).flush(); }

void File::set_error(const std::string& why) { p_->err = why; }

std::uint64_t File::ebml_offset() const { return p_->ebml_at; }

PtoFileType File::classify(const std::string& path) const { return classify_by_extension(path); }

std::string File::external_payload_path(std::uint64_t uid) const {
    if (is_link(uid)) return resolve_link(uid);
    for (const auto& tag : tags_for(uid)) {
        if (tag.name == "_mmfdb_artifact.file_path" && tag.type == PtoType::Text) {
            detail::fs::path p(tag.text);
            if (p.is_absolute()) return p.string();
            detail::fs::path base = detail::fs::u8path(filename()).parent_path();
            return (base / p).string();
        }
    }
    return std::string();
}

namespace {

/// Decode one element header at `at`, bounded by `limit`. Nothing is
/// allocated from what the file says, so a hostile size costs nothing.
bool read_header(FileHandle& f, std::uint64_t at, std::uint64_t limit, Element* e) {
    if (at + 2 > limit) return false;
    unsigned char head[12];
    std::size_t n = static_cast<std::size_t>(limit - at);
    if (n > sizeof(head)) n = sizeof(head);
    if (!f.seek(at) || !f.read(head, n)) return false;
    int len = 1;
    if (head[0] == 0) return false;
    while (len <= 4 && !(head[0] & (0x80 >> (len - 1)))) len++;
    if (len > 4 || static_cast<std::size_t>(len) >= n) return false;
    std::uint32_t id = 0;
    for (int k = 0; k < len; k++) id = (id << 8) | head[k];
    const unsigned char sf = head[len];
    if (sf == 0) return false;
    int slen = 1;
    while (slen <= 8 && !(sf & (0x80 >> (slen - 1)))) slen++;
    if (slen > 8 || static_cast<std::size_t>(len + slen) > n) return false;
    std::uint64_t sz = sf & (0xFF >> slen);
    for (int k = 1; k < slen; k++) sz = (sz << 8) | head[len + k];
    if (sz == ((1ULL << (7 * slen)) - 1)) return false;   // unknown size: never written by PTO
    e->id = id;
    e->name = element_name(id);
    e->offset = at;
    e->data_offset = at + len + slen;
    e->size = sz;
    e->total = len + slen + sz;
    return true;
}

bool is_master(std::uint32_t id) {
    switch (id) {
        case kEBML: case kSegment: case kSeekHead: case kSeek: case kInfo:
        case kAttachments: case kAttachedFile: case kTags: case kTag: case kTargets:
        case kSimpleTag: case kCues: case kCuePoint: case kPtoAnnotations: case kPtoAnnotation:
            return true;
        default:
            return false;
    }
}

/// Walk `[at, limit)` as a sequence of elements at `depth`, descending into
/// masters. Returns false if something did not decode; `problems` says what.
void walk(FileHandle& f, std::uint64_t at, std::uint64_t limit, int depth,
          std::vector<Element>* out, std::vector<Problem>* problems) {
    while (at < limit) {
        Element e;
        if (!read_header(f, at, limit, &e)) {
            if (problems) problems->push_back(Problem{at, "element header does not decode", true});
            return;
        }
        if (e.offset + e.total > limit) {
            if (problems)
                problems->push_back(Problem{at, e.name + std::string(e.name.empty() ? "" : " ") +
                                                    "element reaches past its parent", true});
            return;
        }
        e.depth = depth;
        if (out) out->push_back(e);
        if (problems && e.name.empty() && depth > 0)
            problems->push_back(Problem{at, "unknown element id 0x" + [&] {
                                            char b[16]; std::snprintf(b, sizeof b, "%X", e.id); return std::string(b); }(), false});
        if (is_master(e.id)) walk(f, e.data_offset, e.data_offset + e.size, depth + 1, out, problems);
        at = e.offset + e.total;
    }
    if (problems && at != limit)
        problems->push_back(Problem{at, "children do not fill their parent exactly", true});
}

}  // namespace

const char* element_name(std::uint32_t id) {
    switch (id) {
        case kEBML: return "EBML";
        case kEBMLVersion: return "EBMLVersion";
        case kEBMLReadVersion: return "EBMLReadVersion";
        case kEBMLMaxIDLength: return "EBMLMaxIDLength";
        case kEBMLMaxSizeLen: return "EBMLMaxSizeLength";
        case kDocType: return "DocType";
        case kDocTypeVersion: return "DocTypeVersion";
        case kDocTypeReadVer: return "DocTypeReadVersion";
        case kSegment: return "Segment";
        case kSeekHead: return "SeekHead";
        case kSeek: return "Seek";
        case kSeekID: return "SeekID";
        case kSeekPosition: return "SeekPosition";
        case kInfo: return "Info";
        case kSegmentUUID: return "SegmentUUID";
        case kTitle: return "Title";
        case kMuxingApp: return "MuxingApp";
        case kWritingApp: return "WritingApp";
        case kDateUTC: return "DateUTC";
        case kAttachments: return "Attachments";
        case kAttachedFile: return "AttachedFile";
        case kFileDescr: return "FileDescription";
        case kFileName: return "FileName";
        case kFileMedia: return "FileMediaType";
        case kFileData: return "FileData";
        case kFileUID: return "FileUID";
        case kTags: return "Tags";
        case kTag: return "Tag";
        case kTargets: return "Targets";
        case kTagAttachUID: return "TagAttachmentUID";
        case kSimpleTag: return "SimpleTag";
        case kTagName: return "TagName";
        case kTagString: return "TagString";
        case kTagBinary: return "TagBinary";
        case kVoid: return "Void";
        case kCRC32: return "CRC-32";
        case kCues: return "Cues";
        case kCuePoint: return "CuePoint";
        case kPtoKind: return "PtoKind";
        case kPtoEncoding: return "PtoEncoding";
        case kPtoRowCount: return "PtoRowCount";
        case kPtoRawSize: return "PtoRawSize";
        case kPtoGeneration: return "PtoGeneration";
        case kPtoSeekUID: return "PtoSeekUID";
        case kPtoTagIndex: return "PtoTagIndex";
        case kPtoTagSrcType: return "PtoTagSourceType";
        case kPtoTagUInt: return "PtoTagUInt";
        case kPtoTagInt: return "PtoTagInt";
        case kPtoTagFloat: return "PtoTagFloat";
        case kPtoTagDate: return "PtoTagDate";
        case kPtoTagUID: return "PtoTagUID";
        case kPtoTagUIDs: return "PtoTagUIDs";
        case kPtoTagFloats: return "PtoTagFloats";
        case kPtoTagInts: return "PtoTagInts";
        case kPtoCueUID: return "PtoCueUID";
        case kPtoCueEvent: return "PtoCueEvent";
        case kPtoCueOffset: return "PtoCueOffset";
        case kPtoCueTime: return "PtoCueTime";
        case kPtoBanner: return "PtoBanner";
        case kPtoAnnotations: return "PtoAnnotations";
        case kPtoAnnotation: return "PtoAnnotation";
        case kPtoAnnTarget: return "PtoAnnotationTarget";
        case kPtoAnnFirstRow: return "PtoAnnotationFirstRow";
        case kPtoAnnLastRow: return "PtoAnnotationLastRow";
        case kPtoAnnText: return "PtoAnnotationText";
        case kPtoAnnAuthor: return "PtoAnnotationAuthor";
        case kPtoAnnDate: return "PtoAnnotationDate";
        default: return "";
    }
}

std::vector<Element> File::elements() const {
    std::vector<Element> out;
    if (!is_open()) return out;
    FileHandle& f = const_cast<FileHandle&>(p_->f);
    walk(f, p_->ebml_at, f.length(), 0, &out, nullptr);
    return out;
}

std::vector<Problem> File::verify(bool strict_alignment) const {
    std::vector<Problem> out;
    if (!is_open()) {
        out.push_back(Problem{0, "no file is open", true});
        return out;
    }
    const Impl& m = *p_;
    FileHandle& f = const_cast<FileHandle&>(m.f);
    const std::uint64_t end = f.length();
    std::vector<Element> els;
    walk(f, m.ebml_at, end, 0, &els, &out);

    // The top level: an EBML header, then one Segment that reaches the end.
    std::size_t n_top = 0;
    bool saw_segment = false;
    for (const Element& e : els) {
        if (e.depth != 0) continue;
        n_top++;
        if (n_top == 1 && e.id != kEBML)
            out.push_back(Problem{e.offset, "the first element is not an EBML header", true});
        if (e.id == kSegment) {
            saw_segment = true;
            if (e.offset + e.total != end)
                out.push_back(Problem{e.offset + e.total, std::to_string(end - (e.offset + e.total)) +
                                                              " bytes after the Segment", true});
        }
    }
    if (!saw_segment) out.push_back(Problem{m.ebml_at, "no Segment", true});

    // Payload alignment, and every object's FileUID being the eight octets that
    // let it be rewritten in place.
    for (const Element& e : els) {
        if (e.id == kFileData && e.size != 0 && (e.data_offset % kPayloadAlign) != 0)
            out.push_back(Problem{e.data_offset, "payload is not 8-byte aligned", strict_alignment});
        if (e.id == kFileUID && e.size != kUidOctets)
            out.push_back(Problem{e.offset, "FileUID is " + std::to_string(e.size) +
                                                " octets, not 8 -- cannot be rewritten in place", false});
    }

    // Each index: does its CRC-32 hold, and does every uid it names exist?
    std::vector<std::uint64_t> uids;
    for (const Impl::Slot& sl : m.slots) uids.push_back(sl.meta.uid);
    std::sort(uids.begin(), uids.end());
    for (std::size_t i = 1; i < uids.size(); i++)
        if (uids[i] == uids[i - 1])
            out.push_back(Problem{0, "uid " + std::to_string(uids[i]) + " is used by two objects", true});
    int verified = 0, heads = 0;
    int carry_crc = 0;   // indexes that carry a CRC-32 at all
    for (const Element& e : els) {
        if (e.id != kSeekHead) continue;
        heads++;
        std::vector<unsigned char> body(static_cast<std::size_t>(e.size));
        if (!f.seek(e.data_offset) || !f.read(body.data(), body.size())) continue;
        Cursor c{body.data(), body.size(), 0};
        std::uint32_t cid;
        const unsigned char* d;
        std::uint64_t n;
        bool has_crc = false, ok = false;
        std::size_t after = 0;
        std::uint32_t stored = 0;
        while (c.element(&cid, &d, &n)) {
            if (cid == kCRC32 && n == 4) {
                stored = static_cast<std::uint32_t>(d[0]) | (static_cast<std::uint32_t>(d[1]) << 8) |
                         (static_cast<std::uint32_t>(d[2]) << 16) | (static_cast<std::uint32_t>(d[3]) << 24);
                has_crc = true;
                carry_crc++;
                after = c.i;
            } else if (cid == kSeek) {
                Cursor sc{d, static_cast<std::size_t>(n), 0};
                std::uint32_t sid;
                const unsigned char* sd;
                std::uint64_t sn;
                std::uint64_t uid = 0;
                std::uint64_t pos = 0;
                bool has_pos = false;
                while (sc.element(&sid, &sd, &sn)) {
                    if (sid == kPtoSeekUID) uid = get_uint(sd, sn);
                    if (sid == kSeekPosition) { pos = get_uint(sd, sn); has_pos = true; }
                }
                if (has_pos) {
                    const std::uint64_t target = m.seg_data + pos;
                    bool lands = false;
                    for (const Element& t : els) if (t.offset == target) { lands = true; break; }
                    if (!lands)
                        out.push_back(Problem{e.offset, "a SeekPosition points between elements", true});
                }
                if (uid != 0 && !std::binary_search(uids.begin(), uids.end(), uid) &&
                    m.head_count >= 2 && m.live == (heads - 1))
                    out.push_back(Problem{e.offset, "the live index names uid " + std::to_string(uid) +
                                                        " which is not in the file", true});
            }
        }
        if (has_crc) {
            ok = crc32_ebml(body.data() + after, body.size() - after) == stored;
            if (ok) verified++;
        }
    }
    if (heads == 0) out.push_back(Problem{0, "no SeekHead", true});
    // An index that carries a CRC-32 makes a claim, and at least one such
    // claim must hold. Indexes with no CRC at all are the append-only profile
    // -- a hint of where the directory objects are, every object live -- and
    // a file written that way is conformant, whether it has one or two.
    if (carry_crc > 0 && verified == 0)
        out.push_back(Problem{0, "an index carries a CRC-32 and none verifies", true});
    return out;
}

std::vector<PtoExtent> File::free_extents() const {
    std::vector<PtoExtent> out;
    // With the space the next commit frees: it is no reason to keep the file.
    const std::vector<std::pair<std::uint64_t, std::uint64_t> >* lists[2] = {
            &p_->freelist, &p_->retired};
    out.reserve(lists[0]->size() + lists[1]->size());
    for (int k = 0; k < 2; k++) {
        for (std::size_t i = 0; i < lists[k]->size(); i++) {
            PtoExtent e;
            e.offset = (*lists[k])[i].first;
            e.bytes = (*lists[k])[i].second;
            out.push_back(e);
        }
    }
    return out;
}

// --- commit -------------------------------------------------------------------------

bool File::commit() {
    Impl& m = *p_;
    m.err.clear();
    if (!m.writable) return m.fail("opened read-only");

    // Reject an already oversized directory before rewriting live metadata.
    // Placement can grow its entries, so write_seekhead checks the final size too.
    const int spare = 1 - m.live;
    if (!m.seekhead_fits(spare, m.build_seekhead(m.generation + 1))) return false;

    Buf info = m.build_info();
    if (!m.place(info, &m.info_at, &m.info_bytes)) return false;
    Buf tags = m.build_tags();
    if (!m.tags.empty() || m.tags_at != 0)
        if (!m.place(tags, &m.tags_at, &m.tags_bytes)) return false;
    Buf notes = m.build_notes();
    if (!m.notes.empty() || m.notes_at != 0)
        if (!m.place(notes, &m.notes_at, &m.notes_bytes)) return false;
    Buf cues = m.build_cuepoints();
    if (!m.cuepoints.empty() || m.cues_at != 0)
        if (!m.place(cues, &m.cues_at, &m.cues_bytes)) return false;

    if (!m.patch_segment_size()) return m.fail("write failed");
    m.f.flush();

    // The index that is not live, so a crash here falls back to the one that is.
    if (!m.write_seekhead(spare, m.generation + 1)) return false;
    m.f.flush();

    m.live = spare;
    m.generation += 1;
    m.settle();
    m.f.flush();
    m.dirty = false;
    return true;
}

bool File::compact(const std::string& to, bool tight, double reserve) {
    Impl& m = *p_;
    m.err.clear();
    if (reserve < 0.0) return m.fail("a negative reserve is not a fraction");
    File out;
    // The copy's index is sized for this file's objects and as many again: a
    // fixed reserve would hand back the very index that sent the caller here.
    if (!out.create(to, m.title, m.banner, 2 * m.slots.size())) return m.fail(out.error());
    out.set_writing_app(m.writing_app);
    out.p_->align_payloads = !tight;
    for (std::size_t i = 0; i < m.slots.size(); i++) {
        const PtoObject& o = m.slots[i].meta;
        const std::uint64_t room =
                static_cast<std::uint64_t>(static_cast<double>(o.size) * reserve);
        // Streamed, not read: this is the one operation that touches every
        // payload in the file, so materialising them would make compacting an
        // eight-gigabyte container need eight gigabytes of memory -- for the
        // job whose entire purpose is to make the file smaller.
        bool copied = true;
        const std::uint64_t made = out.p_->emit_object(
                o.kind, o.encoding, o.name, o.size, room,
                [&](FileHandle& dst) {
                    // A reference (no bytes of its own) stays a reference:
                    // streaming it would resolve external_payload_path and
                    // copy the referenced file in. The tags that carry the
                    // reference come across with set_tags below.
                    if (o.size == 0) return true;
                    copied = stream_stored(o.uid, [&](const void* block, std::size_t n) {
                        return dst.write(block, n);
                    });
                    return copied;
                },
                o.media_type, o.rows, o.raw_size);
        // A failed copy already left its reason in this file's error, since
        // `stream` reads from here; a failed write left it in the new one's.
        if (made == 0) return copied ? m.fail(out.error()) : false;
        // Keep the identity: everything that refers to this object refers to it
        // by uid, and compaction is not supposed to be observable.
        Impl::Slot* s = out.p_->find(made);
        s->meta.uid = o.uid;
        Buf u;
        u.uint_elem_fixed(kFileUID, o.uid, kUidOctets);
        if (!out.p_->f.at(s->att_size_at + kWideSize, u.b.data(), u.b.size()))
            return m.fail("write failed");
    }
    out.set_tags(m.tags);
    for (std::size_t i = 0; i < m.notes.size(); i++) out.add_annotation(m.notes[i]);
    // Cues survive: they address a byte offset INTO a payload, and compaction
    // moves payloads without changing one of them.
    out.p_->cuepoints = m.cuepoints;
    return out.commit() ? true : m.fail(out.error());
}

// --- probing --------------------------------------------------------------------

// --- tables ---------------------------------------------------------------------

std::uint64_t pto_add_store(File& file, const std::string& kind,
                            const std::string& name, const DataStore& store,
                            std::uint64_t reserve) {
    return pto_add_store(file, kind, name, store, reserve, StoreOptions());
}

namespace detail {

bool PtoStoreStream::begin(File& file, const std::string& kind, const std::string& name,
                           PtoStoreStream* out) {
    File::Impl& m = *file.p_;
    m.err.clear();
    if (!m.writable) return m.fail("opened read-only");
    if (m.streaming) return m.fail("a store is already being streamed into the container");
    // This lays down its own header rather than going through emit_object, so
    // it needs the name gate of its own. See why_name_cannot_be_written.
    {
        const std::string bad = why_name_cannot_be_written(name);
        if (!bad.empty()) return m.fail(bad);
    }
    PtoStoreStream& o = *out;
    o = PtoStoreStream();
    o.file = &file;
    o.uid = unused_uid(m.slots);
    o.kind = kind;
    o.name = name;

    Buf head;
    head.uint_elem_fixed(kFileUID, o.uid, kUidOctets);
    head.text_elem(kPtoKind, kind);
    head.text_elem(kPtoEncoding, "dstore");
    if (!name.empty()) head.text_elem(kFileName, name);
    head.text_elem(kFileMedia, "application/x-dstore");
    // Always present and always 8 octets, even for an empty table: an update
    // that finds a different number of rows patches this in place, and a
    // packed width would not have the byte a grown count needs.
    head.uint_elem_fixed(kPtoRowCount, 0, 8);
    o.head_bytes = head.b.size();

    // The size is not known until the store has been written, so this always
    // appends -- there is no hole to look for one that fits. The three sizes
    // are written wide and patched afterwards, which is what RFC 8794 permits
    // an over-wide Data Size for.
    //
    // The payload is aligned the same way \ref File::Impl::padding aligns one,
    // and it matters more here than anywhere: a .dstore's own blob offsets are
    // 8-aligned RELATIVE TO THE STORE, so they are only 8-aligned in the file
    // if the store itself begins on a boundary.
    const std::uint64_t before_payload = header_before_payload(head.b.size());
    const std::uint64_t at_raw = m.seg_data + m.seg_bytes;
    const std::uint64_t pad = m.padding(at_raw, before_payload);
    if (pad != 0) {
        if (!m.write_void(at_raw, pad)) return false;
        m.seg_bytes += pad;
    }
    o.at = at_raw + pad;

    Buf prefix;
    prefix.put_id(kAttachments);
    prefix.put_size(0, kWideSize);
    prefix.put_id(kAttachedFile);
    prefix.put_size(0, kWideSize);
    prefix.raw(head.b.data(), head.b.size());
    prefix.put_id(kFileData);
    prefix.put_size(0, kWideSize);
    if (prefix.b.size() != before_payload)
        return m.fail("internal: the object header is not the size it was computed to be");
    o.prefix_bytes = prefix.b.size();

    if (!m.f.at(o.at, prefix.b.data(), prefix.b.size())) return m.fail("write failed");
    m.streaming = true;
    return true;
}

std::FILE* PtoStoreStream::handle() const { return file->p_->f.get(); }

std::uint64_t PtoStoreStream::payload() const { return at + prefix_bytes; }

std::uint64_t PtoStoreStream::finish(std::uint64_t n, std::uint64_t rows, std::uint64_t reserve) {
    File::Impl& m = *file->p_;
    m.streaming = false;
    if (n == 0) { m.fail("could not write the store into the container"); return 0; }

    const std::uint64_t att_payload = head_bytes + id_octets(kFileData) + kWideSize + n;
    const std::uint64_t att_total = id_octets(kAttachedFile) + kWideSize + att_payload;
    const std::uint64_t elem_total = id_octets(kAttachments) + kWideSize + att_total;

    File::Impl::Slot s;
    s.meta.uid = uid;
    s.meta.kind = kind;
    s.meta.encoding = "dstore";
    s.meta.media_type = "application/x-dstore";
    s.meta.name = name;
    s.meta.rows = rows;
    s.elem_at = at;
    s.elem_bytes = elem_total;
    s.seg_size_at = at + id_octets(kAttachments);
    s.att_size_at = s.seg_size_at + kWideSize + id_octets(kAttachedFile);
    s.data_size_at = at + prefix_bytes - kWideSize;
    s.rows_at = s.att_size_at + kWideSize + head_bytes - 8;
    s.meta.offset = at + prefix_bytes;
    s.meta.size = n;

    Buf a, b, c;
    a.put_size(att_total, kWideSize);
    b.put_size(att_payload, kWideSize);
    c.put_size(n, kWideSize);
    unsigned char row_bytes[8];
    for (int k = 0; k < 8; ++k) row_bytes[k] = static_cast<unsigned char>(rows >> (8 * (7 - k)));
    if (!m.f.at(s.seg_size_at, a.b.data(), a.b.size()) ||
        !m.f.at(s.att_size_at, b.b.data(), b.b.size()) ||
        !m.f.at(s.data_size_at, c.b.data(), c.b.size()) ||
        !m.f.at(s.rows_at, row_bytes, 8)) {
        m.fail("write failed");
        return 0;
    }

    if (reserve != 0 && reserve < kMinVoid) reserve = kMinVoid;
    m.seg_bytes += elem_total + reserve;
    if (reserve != 0 && !m.write_void(at + elem_total, reserve)) return 0;
    s.slack_at = reserve ? at + elem_total : 0;
    s.slack_bytes = reserve;
    s.meta.capacity = n + reserve;

    m.slots.push_back(s);
    m.dirty = true;
    return s.meta.uid;
}

void PtoStoreStream::abandon() {
    if (file != nullptr) file->p_->streaming = false;
    file = nullptr;
}

}  // namespace detail

std::uint64_t pto_add_store(File& file, const std::string& kind,
                            const std::string& name, const DataStore& store,
                            std::uint64_t reserve, const StoreOptions& options) {
    detail::PtoStoreStream stream;
    if (!detail::PtoStoreStream::begin(file, kind, name, &stream)) return 0;
    const std::uint64_t n = write_store_at(stream.handle(), store, options);
    return stream.finish(n, store.n_rows(), reserve);
}

bool pto_update_store(File& file, std::uint64_t uid, const DataStore& store) {
    return pto_update_store(file, uid, store, StoreOptions());
}

bool pto_update_store(File& file, std::uint64_t uid, const DataStore& store,
                      const StoreOptions& options) {
    // Unlike pto_add_store this buffers, because File::update has to know
    // the length before it can decide whether the new payload fits where the
    // old one was -- and fitting is the whole point of an update. A table being
    // recomputed is megabytes; a photon stream that is not should be added once
    // and left alone.
    std::FILE* tmp = std::tmpfile();
    if (tmp == nullptr) return file.p_->fail("no temporary file to serialise into");
    const std::uint64_t n = write_store_at(tmp, store, options);
    std::vector<unsigned char> bytes(static_cast<std::size_t>(n));
    bool ok = n != 0 && std::fseek(tmp, 0, SEEK_SET) == 0 &&
              (bytes.empty() || std::fread(bytes.data(), 1, bytes.size(), tmp) == bytes.size());
    std::fclose(tmp);
    if (!ok) return file.p_->fail("could not serialise the store");

    // The row count lives in the object header, which update() does not touch.
    // Set it before the call so a relocating update writes it into the fresh
    // header, and patch it after so an in-place update corrects the old one.
    File::Impl& m = *file.p_;
    const std::uint64_t rows = store.n_rows();
    if (File::Impl::Slot* s = m.find(uid)) s->meta.rows = rows;
    if (!file.update(uid, bytes.data(), bytes.size())) return false;
    if (File::Impl::Slot* s = m.find(uid)) {
        s->meta.rows = rows;
        if (s->rows_at != 0) {
            Buf r;
            r.be(rows, 8);
            if (!m.f.at(s->rows_at, r.b.data(), r.b.size()))
                return m.fail("write failed");
        }
    }
    return true;
}

void pto_mark_sidecar(File& file, std::uint64_t uid, std::uint64_t primary) {
    PtoTag t;
    t.name = kPtoSidecarTag;
    t.type = PtoType::UID;
    t.target = uid;
    t.u = primary;
    file.add_tag(t);
}

PtoObject pto_store_region(const File& file, std::uint64_t uid) {
    const File::Impl& m = *file.p_;
    const File::Impl::Slot* s = m.find(uid);
    if (s == nullptr) throw std::runtime_error("no object with that uid");
    if (split_encoding(s->meta.encoding).inner != "dstore")
        throw std::runtime_error("object " + std::to_string(uid) + " is encoded as '" +
                                 s->meta.encoding + "', not 'dstore'");
    // Not incidental: a store added in this session may still be in the stdio
    // buffer, and the store reader opens the path again rather than sharing
    // this handle.
    const_cast<FileHandle&>(m.f).flush();
    return s->meta;
}

namespace {
/// Whether the store object is coded as a whole (`dstore+zstd`), in which case
/// it is read through memory, decoded first.
bool store_is_coded(const PtoObject& o) { return !split_encoding(o.encoding).codec.empty(); }
}  // namespace

void pto_read_store(const File& file, std::uint64_t uid, DataStore& out) {
    const PtoObject o = pto_store_region(file, uid);
    if (store_is_coded(o)) {
        const std::vector<unsigned char> bytes = file.read(uid);
        read_store_into(out, bytes.data(), bytes.size());
        return;
    }
    read_store_into(out, file.filename(), o.offset, o.size);
}

void pto_read_store(const File& file, std::uint64_t uid, DataStore& out,
                    const std::vector<std::string>& columns) {
    const PtoObject o = pto_store_region(file, uid);
    if (store_is_coded(o)) {
        const std::vector<unsigned char> bytes = file.read(uid);
        read_store_into(out, bytes.data(), bytes.size(), columns);
        return;
    }
    read_store_into(out, file.filename(), o.offset, o.size, columns);
}

void pto_read_store(const File& file, std::uint64_t uid, DataStore& out,
                    const std::vector<std::string>& columns,
                    std::uint64_t first_row, std::uint64_t n_rows) {
    const PtoObject o = pto_store_region(file, uid);
    if (store_is_coded(o)) {
        const std::vector<unsigned char> bytes = file.read(uid);
        read_store_into(out, bytes.data(), bytes.size(), columns, first_row, n_rows);
        return;
    }
    read_store_into(out, file.filename(), o.offset, o.size, columns, first_row, n_rows);
}

std::vector<std::string> pto_store_columns(const File& file, std::uint64_t uid,
                                           const std::string& group) {
    try {
        const PtoObject o = pto_store_region(file, uid);
        if (store_is_coded(o)) {
            const std::vector<unsigned char> bytes = file.read(uid);
            return store_columns(bytes.data(), bytes.size(), group);
        }
        return store_columns(file.filename(), o.offset, o.size, group);
    } catch (const std::exception&) {
        return std::vector<std::string>();
    }
}

std::vector<std::string> pto_store_groups(const File& file, std::uint64_t uid) {
    try {
        const PtoObject o = pto_store_region(file, uid);
        if (store_is_coded(o)) {
            const std::vector<unsigned char> bytes = file.read(uid);
            return store_groups(bytes.data(), bytes.size());
        }
        return store_groups(file.filename(), o.offset, o.size);
    } catch (const std::exception&) {
        return std::vector<std::string>();
    }
}

// --- probing --------------------------------------------------------------------

bool is_pto_file(const std::string& filename) {
    FileHandle f;
    if (!f.open(filename, "rb")) return false;
    std::uint64_t at = 0;
    if (!find_ebml_header(f, &at)) return false;
    std::uint32_t id = 0;
    std::vector<unsigned char> payload;
    std::uint64_t total = 0;
    if (!read_element(f, at, &id, &payload, &total, nullptr) || id != kEBML) return false;
    Cursor c{payload.data(), payload.size(), 0};
    std::uint32_t cid;
    const unsigned char* d;
    std::uint64_t n;
    while (c.element(&cid, &d, &n))
        if (cid == kDocType) return get_text(d, n) == "pto";
    return false;
}

// --- addresses -------------------------------------------------------------------

namespace {

/// The member path as `/`-joined text: separators normalised, empty segments dropped.
std::string clean_member(const std::string& text) {
    std::string out;
    std::string segment;
    auto flush = [&]() {
        if (segment.empty()) return;
        if (!out.empty()) out += '/';
        out += segment;
        segment.clear();
    };
    for (char c : text) {
        if (detail::fs::is_sep(c)) flush();
        else segment += c;
    }
    flush();
    return out;
}

}  // namespace

Address split_address(const std::string& address) {
    Address out;
    // Every separator ends a candidate prefix, and so does the end of the text;
    // the first candidate that is a regular file is the container.
    for (std::size_t i = 0; i <= address.size(); i++) {
        if (i < address.size() && !detail::fs::is_sep(address[i])) continue;
        if (i == 0) continue;   // a leading separator is the root, never a file
        const std::string prefix = address.substr(0, i);
        std::error_code ec;
        if (!detail::fs::is_regular_file(detail::fs::u8path(prefix), ec)) continue;
        out.container = prefix;
        out.member = i < address.size() ? clean_member(address.substr(i + 1)) : std::string();
        out.found = true;
        return out;
    }
    return out;
}

bool resolve_member(const File& file, const std::string& member, AddressTarget& target,
                    std::string* why) {
    target = AddressTarget();
    const std::string path = clean_member(member);
    if (path.empty()) return true;
    if (const std::uint64_t uid = file.find(path)) {
        target.uid = uid;
        return true;
    }
    // The shortest leading prefix that names an object: a container stored as a
    // member, whose own members are the rest.
    for (std::size_t i = path.find('/'); i != std::string::npos; i = path.find('/', i + 1)) {
        if (const std::uint64_t uid = file.find(path.substr(0, i))) {
            target.uid = uid;
            target.rest = path.substr(i + 1);
            return true;
        }
    }
    if (why) *why = "no object named '" + path + "' in " + file.filename();
    return false;
}

bool File::open_address(const std::string& address, AddressTarget* target, bool writable) {
    const Address a = split_address(address);
    if (!a) {
        p_->err = "no part of '" + address + "' is an existing file";
        return false;
    }
    if (!open(a.container, writable)) return false;
    AddressTarget found;
    std::string why;
    if (!resolve_member(*this, a.member, found, &why)) {
        close();
        p_->err = why;
        return false;
    }
    // An address that goes on below a link goes on inside the linked file:
    // `proj.cs.pto/m000.pto/burstwise/bursts` with m000.pto linked opens m000.pto.
    while (found.uid != 0 && !found.rest.empty() && is_link(found.uid)) {
        const std::string inner = resolve_link(found.uid, &why);
        if (inner.empty()) { close(); p_->err = why; return false; }
        const std::string rest = found.rest;
        close();
        if (!open(inner, writable)) return false;
        if (!resolve_member(*this, rest, found, &why)) { close(); p_->err = why; return false; }
    }
    if (target) *target = found;
    return true;
}

// --- file links ------------------------------------------------------------------

namespace {

/// SHA-256 (FIPS 180-4), fed in blocks.
class Sha256 {
public:
    Sha256() {
        static const std::uint32_t init[8] = {0x6a09e667u, 0xbb67ae85u, 0x3c6ef372u, 0xa54ff53au,
                                              0x510e527fu, 0x9b05688cu, 0x1f83d9abu, 0x5be0cd19u};
        std::memcpy(h_, init, sizeof h_);
    }
    void update(const unsigned char* p, std::size_t n) {
        bits_ += static_cast<std::uint64_t>(n) * 8u;
        while (n > 0) {
            const std::size_t take = std::min<std::size_t>(64 - used_, n);
            std::memcpy(buf_ + used_, p, take);
            used_ += take;
            p += take;
            n -= take;
            if (used_ == 64) { block(buf_); used_ = 0; }
        }
    }
    std::string hex() {
        const std::uint64_t bits = bits_;
        const unsigned char one = 0x80;
        update(&one, 1);
        const unsigned char zero = 0;
        while (used_ != 56) update(&zero, 1);
        unsigned char len[8];
        for (int i = 0; i < 8; i++) len[i] = static_cast<unsigned char>(bits >> (56 - 8 * i));
        update(len, 8);
        static const char* digits = "0123456789abcdef";
        std::string out;
        for (std::uint32_t w : h_)
            for (int i = 3; i >= 0; i--) {
                const unsigned char b = static_cast<unsigned char>(w >> (8 * i));
                out += digits[b >> 4];
                out += digits[b & 15];
            }
        return out;
    }

private:
    static std::uint32_t rotr(std::uint32_t x, int n) { return (x >> n) | (x << (32 - n)); }
    void block(const unsigned char* p) {
        static const std::uint32_t k[64] = {
            0x428a2f98u, 0x71374491u, 0xb5c0fbcfu, 0xe9b5dba5u, 0x3956c25bu, 0x59f111f1u, 0x923f82a4u, 0xab1c5ed5u,
            0xd807aa98u, 0x12835b01u, 0x243185beu, 0x550c7dc3u, 0x72be5d74u, 0x80deb1feu, 0x9bdc06a7u, 0xc19bf174u,
            0xe49b69c1u, 0xefbe4786u, 0x0fc19dc6u, 0x240ca1ccu, 0x2de92c6fu, 0x4a7484aau, 0x5cb0a9dcu, 0x76f988dau,
            0x983e5152u, 0xa831c66du, 0xb00327c8u, 0xbf597fc7u, 0xc6e00bf3u, 0xd5a79147u, 0x06ca6351u, 0x14292967u,
            0x27b70a85u, 0x2e1b2138u, 0x4d2c6dfcu, 0x53380d13u, 0x650a7354u, 0x766a0abbu, 0x81c2c92eu, 0x92722c85u,
            0xa2bfe8a1u, 0xa81a664bu, 0xc24b8b70u, 0xc76c51a3u, 0xd192e819u, 0xd6990624u, 0xf40e3585u, 0x106aa070u,
            0x19a4c116u, 0x1e376c08u, 0x2748774cu, 0x34b0bcb5u, 0x391c0cb3u, 0x4ed8aa4au, 0x5b9cca4fu, 0x682e6ff3u,
            0x748f82eeu, 0x78a5636fu, 0x84c87814u, 0x8cc70208u, 0x90befffau, 0xa4506cebu, 0xbef9a3f7u, 0xc67178f2u};
        std::uint32_t w[64];
        for (int i = 0; i < 16; i++)
            w[i] = (std::uint32_t(p[4 * i]) << 24) | (std::uint32_t(p[4 * i + 1]) << 16) |
                   (std::uint32_t(p[4 * i + 2]) << 8) | std::uint32_t(p[4 * i + 3]);
        for (int i = 16; i < 64; i++) {
            const std::uint32_t s0 = rotr(w[i - 15], 7) ^ rotr(w[i - 15], 18) ^ (w[i - 15] >> 3);
            const std::uint32_t s1 = rotr(w[i - 2], 17) ^ rotr(w[i - 2], 19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16] + s0 + w[i - 7] + s1;
        }
        std::uint32_t a = h_[0], b = h_[1], c = h_[2], d = h_[3], e = h_[4], f = h_[5], g = h_[6], h = h_[7];
        for (int i = 0; i < 64; i++) {
            const std::uint32_t t1 = h + (rotr(e, 6) ^ rotr(e, 11) ^ rotr(e, 25)) + ((e & f) ^ (~e & g)) + k[i] + w[i];
            const std::uint32_t t2 = (rotr(a, 2) ^ rotr(a, 13) ^ rotr(a, 22)) + ((a & b) ^ (a & c) ^ (b & c));
            h = g; g = f; f = e; e = d + t1; d = c; c = b; b = a; a = t1 + t2;
        }
        h_[0] += a; h_[1] += b; h_[2] += c; h_[3] += d; h_[4] += e; h_[5] += f; h_[6] += g; h_[7] += h;
    }
    std::uint32_t h_[8];
    unsigned char buf_[64] = {};
    std::size_t used_ = 0;
    std::uint64_t bits_ = 0;
};

const PtoTag* tag_named(const std::vector<PtoTag>& tags, const char* name) {
    for (const PtoTag& t : tags)
        if (t.name == name) return &t;
    return nullptr;
}

/// The record under one prefix ("pto.link." or "pto.packed."), from an object's tags.
bool read_record(const std::vector<PtoTag>& tags, bool packed, LinkInfo& out) {
    const PtoTag* p = tag_named(tags, packed ? kPtoPackedPath : kPtoLinkPath);
    if (p == nullptr || p->type != PtoType::Text) return false;
    out.path = p->text;
    if (const PtoTag* t = tag_named(tags, packed ? kPtoPackedSize : kPtoLinkSize)) out.size = t->u;
    if (const PtoTag* t = tag_named(tags, packed ? kPtoPackedSha256 : kPtoLinkSha256)) out.sha256 = t->text;
    if (const PtoTag* t = tag_named(tags, packed ? kPtoPackedMtime : kPtoLinkMtime)) out.mtime = t->i;
    if (const PtoTag* t = tag_named(tags, packed ? kPtoPackedUri : kPtoLinkUri)) out.uri = t->text;
    return true;
}

/// The resolvers of remote link targets, by lowercased scheme. Process-wide.
struct ResolverRegistry {
    std::mutex mu;
    std::map<std::string, LinkResolver> by_scheme;
};
ResolverRegistry& resolvers() {
    static ResolverRegistry r;
    return r;
}

/// Fetch `uri` through its scheme's resolver into `local`; `why` on failure.
bool fetch_uri(const LinkInfo& li, const std::string& uri, std::string& local, std::string& why) {
    const std::string scheme = link_uri_scheme(uri);
    LinkResolver fn;
    {
        ResolverRegistry& r = resolvers();
        std::lock_guard<std::mutex> lock(r.mu);
        auto it = r.by_scheme.find(scheme);
        if (it == r.by_scheme.end()) {
            why = "no resolver registered for '" + scheme + "://' links (" + uri + ")";
            return false;
        }
        fn = it->second;
    }
    try {
        local = fn(li, uri);
    } catch (const std::exception& e) {
        why = "could not fetch " + uri + ": " + e.what();
        return false;
    } catch (...) {
        why = "could not fetch " + uri;
        return false;
    }
    if (local.empty()) {
        why = "could not fetch " + uri;
        return false;
    }
    return true;
}

/// The target's file name: the path's, or for a URI the last segment of its path.
std::string target_name(const LinkInfo& li) {
    if (!is_link_uri(li.path)) return detail::fs::u8path(li.path).filename().string();
    std::string rest = li.path.substr(li.path.find("://") + 3);
    const std::size_t cut = rest.find_first_of("?#");
    if (cut != std::string::npos) rest.erase(cut);
    while (!rest.empty() && rest.back() == '/') rest.pop_back();
    const std::size_t slash = rest.rfind('/');
    return slash == std::string::npos ? rest : rest.substr(slash + 1);
}

/// The container's directory, absolute.
std::string container_dir(const File& f) {
    return detail::fs::u8path(detail::fs::absolute(f.filename())).parent_path().generic_string();
}

/// The target as a link records it: relative to `dir`, absolute across volumes.
std::string recorded_path(const std::string& target_abs, const std::string& dir) {
    if (!detail::fs::same_volume(target_abs, dir)) return target_abs;
    std::error_code ec;
    return detail::fs::relative(detail::fs::u8path(target_abs), detail::fs::u8path(dir), ec)
            .generic_string();
}

struct Located {
    LinkStatus status = LinkStatus::Missing;
    std::string path;
    std::uint64_t size = 0;
    std::string why;   ///< a remote target's reason, when it could not be fetched
};

/// Where a link's target is. A URI target goes through its resolver; a file
/// target is looked for at the recorded path, then by name beside the
/// container, then through the record's fallback URI.
Located locate_target(const File& f, const LinkInfo& li) {
    Located out;
    auto take = [&](const std::string& t) {
        std::error_code ec;
        if (!detail::fs::is_regular_file(detail::fs::u8path(t), ec)) return false;
        out.path = t;
        out.size = static_cast<std::uint64_t>(detail::fs::file_size(detail::fs::u8path(t), ec));
        out.status = out.size == li.size ? LinkStatus::Ok : LinkStatus::SizeChanged;
        return true;
    };
    if (is_link_uri(li.path)) {
        std::string local;
        if (fetch_uri(li, li.path, local, out.why) && !take(local))
            out.why = li.path + " resolved to " + local + ", which is not a file";
        return out;
    }
    const std::string dir = container_dir(f);
    const detail::fs::path recorded = detail::fs::u8path(li.path);
    std::vector<std::string> tries;
    tries.push_back(recorded.is_absolute() ? recorded.string() : (detail::fs::u8path(dir) / recorded).string());
    const std::string beside = (detail::fs::u8path(dir) / recorded.filename()).string();
    if (beside != tries[0]) tries.push_back(beside);
    for (const std::string& t : tries)
        if (take(t)) return out;
    if (!li.uri.empty()) {
        std::string local, why;
        if (fetch_uri(li, li.uri, local, why)) {
            if (take(local)) return out;
            out.why = li.uri + " resolved to " + local + ", which is not a file";
        } else {
            out.why = why;
        }
    }
    return out;
}

/// Write a link record under one prefix, replacing whatever both prefixes held.
void write_record(File& f, std::uint64_t uid, bool packed, const LinkInfo& li) {
    for (const char* n : {kPtoLinkPath, kPtoLinkSize, kPtoLinkSha256, kPtoLinkMtime, kPtoLinkUri,
                          kPtoPackedPath, kPtoPackedSize, kPtoPackedSha256, kPtoPackedMtime,
                          kPtoPackedUri})
        f.clear_tags(uid, n);
    PtoTag t;
    t.target = uid;
    t.name = packed ? kPtoPackedPath : kPtoLinkPath; t.type = PtoType::Text; t.text = li.path;
    f.add_tag(t);
    t = PtoTag(); t.target = uid;
    t.name = packed ? kPtoPackedSize : kPtoLinkSize; t.type = PtoType::UInt; t.u = li.size;
    f.add_tag(t);
    t = PtoTag(); t.target = uid;
    t.name = packed ? kPtoPackedSha256 : kPtoLinkSha256; t.type = PtoType::Text; t.text = li.sha256;
    f.add_tag(t);
    if (li.mtime != 0) {
        t = PtoTag(); t.target = uid;
        t.name = packed ? kPtoPackedMtime : kPtoLinkMtime; t.type = PtoType::Int; t.i = li.mtime;
        f.add_tag(t);
    }
    if (!li.uri.empty()) {
        t = PtoTag(); t.target = uid;
        t.name = packed ? kPtoPackedUri : kPtoLinkUri; t.type = PtoType::Text; t.text = li.uri;
        f.add_tag(t);
    }
}

/// The file an object of size zero reads: a link's checked target, or the
/// application's reference (external_payload_path). Empty, with `why` filled
/// for a link that does not resolve -- an error, never an empty payload.
std::string link_or_external(const File& f, std::uint64_t uid, std::string* why) {
    if (f.is_link(uid)) return f.resolve_link(uid, why);
    return f.external_payload_path(uid);
}

}  // namespace

bool is_link_uri(const std::string& s) {
    const std::size_t at = s.find("://");
    if (at == std::string::npos || at < 2) return false;
    if (!std::isalpha(static_cast<unsigned char>(s[0]))) return false;
    for (std::size_t i = 1; i < at; i++) {
        const unsigned char c = static_cast<unsigned char>(s[i]);
        if (!std::isalnum(c) && c != '+' && c != '-' && c != '.') return false;
    }
    return true;
}

std::string link_uri_scheme(const std::string& s) {
    if (!is_link_uri(s)) return std::string();
    return detail::lowered(s.substr(0, s.find("://")));
}

void register_link_resolver(const std::string& scheme, LinkResolver resolver) {
    ResolverRegistry& r = resolvers();
    std::lock_guard<std::mutex> lock(r.mu);
    r.by_scheme[detail::lowered(scheme)] = std::move(resolver);
}

bool unregister_link_resolver(const std::string& scheme) {
    ResolverRegistry& r = resolvers();
    std::lock_guard<std::mutex> lock(r.mu);
    return r.by_scheme.erase(detail::lowered(scheme)) > 0;
}

bool has_link_resolver(const std::string& scheme) {
    ResolverRegistry& r = resolvers();
    std::lock_guard<std::mutex> lock(r.mu);
    return r.by_scheme.count(detail::lowered(scheme)) > 0;
}

std::vector<std::string> link_resolver_schemes() {
    ResolverRegistry& r = resolvers();
    std::lock_guard<std::mutex> lock(r.mu);
    std::vector<std::string> out;
    for (const auto& kv : r.by_scheme) out.push_back(kv.first);
    return out;
}

const char* link_status_name(LinkStatus s) {
    switch (s) {
        case LinkStatus::Ok: return "ok";
        case LinkStatus::Missing: return "missing";
        case LinkStatus::SizeChanged: return "size changed";
        case LinkStatus::HashChanged: return "hash changed";
    }
    return "?";
}

std::string sha256_hex(const unsigned char* data, std::size_t n) {
    Sha256 h;
    h.update(data, n);
    return h.hex();
}

std::string sha256_file(const std::string& path) {
    FileHandle in;
    if (!in.open(path, "rb")) return std::string();
    std::error_code ec;
    std::uint64_t left = static_cast<std::uint64_t>(detail::fs::file_size(detail::fs::u8path(path), ec));
    if (ec) return std::string();
    Sha256 h;
    std::vector<unsigned char> chunk(1u << 20);
    while (left > 0) {
        const std::size_t take = static_cast<std::size_t>(left < chunk.size() ? left : chunk.size());
        if (!in.read(chunk.data(), take)) return std::string();
        h.update(chunk.data(), take);
        left -= take;
    }
    return h.hex();
}

std::uint64_t File::add_link(const std::string& path, const std::string& name,
                             const std::string& kind, const std::string& encoding,
                             const std::string& media_type, const std::string& source_uri) {
    Impl& m = *p_;
    m.err.clear();
    std::error_code ec;
    if (!detail::fs::is_regular_file(detail::fs::u8path(path), ec)) {
        m.fail("cannot link " + path + ": not a file");
        return 0;
    }
    LinkInfo li;
    li.size = static_cast<std::uint64_t>(detail::fs::file_size(detail::fs::u8path(path), ec));
    li.sha256 = sha256_file(path);
    if (li.sha256.empty()) { m.fail("cannot read " + path); return 0; }
    li.mtime = detail::fs::mtime_of(detail::fs::u8path(path));
    li.path = recorded_path(detail::fs::absolute(path), container_dir(*this));
    li.uri = source_uri;
    const PtoFileType t = classify(path);
    const std::string label = name.empty() ? detail::fs::u8path(path).filename().string() : name;
    const std::uint64_t uid = m.emit_object(kind.empty() ? t.kind : kind,
                                            encoding.empty() ? t.encoding : encoding, label, 0, 0,
                                            [](FileHandle&) { return true; },
                                            media_type.empty() ? t.media_type : media_type);
    if (uid == 0) return 0;
    write_record(*this, uid, false, li);
    return uid;
}

std::uint64_t File::add_uri_link(const std::string& uri, std::uint64_t size,
                                 const std::string& sha256, const std::string& name,
                                 const std::string& kind, const std::string& encoding,
                                 const std::string& media_type) {
    Impl& m = *p_;
    m.err.clear();
    if (!is_link_uri(uri)) {
        m.fail("not a URI link target: " + uri);
        return 0;
    }
    if (sha256.size() != 64 ||
        sha256.find_first_not_of("0123456789abcdef") != std::string::npos) {
        m.fail("a URI link needs the target's SHA-256 as 64 lowercase hex digits");
        return 0;
    }
    LinkInfo li;
    li.path = uri;
    li.size = size;
    li.sha256 = sha256;
    std::string label = name;
    if (label.empty()) label = target_name(li);
    if (label.empty()) label = uri;
    const std::uint64_t uid = m.emit_object(kind.empty() ? "attachment" : kind,
                                            encoding.empty() ? "raw" : encoding, label, 0, 0,
                                            [](FileHandle&) { return true; }, media_type);
    if (uid == 0) return 0;
    write_record(*this, uid, false, li);
    return uid;
}

bool File::is_link(std::uint64_t uid) const {
    for (const PtoTag& t : p_->tags)
        if (t.target == uid && t.name == kPtoLinkPath) return true;
    return false;
}

bool File::is_packed(std::uint64_t uid) const {
    for (const PtoTag& t : p_->tags)
        if (t.target == uid && t.name == kPtoPackedPath) return true;
    return false;
}

LinkInfo File::link(std::uint64_t uid) const {
    LinkInfo li;
    if (!read_record(tags_for(uid), false, li))
        throw std::invalid_argument("object " + std::to_string(uid) + " is not a link");
    li.uid = uid;
    return li;
}

std::string File::resolve_link(std::uint64_t uid, std::string* why) const {
    LinkInfo li;
    if (!read_record(tags_for(uid), false, li)) {
        if (why) *why = "object " + std::to_string(uid) + " is not a link";
        return std::string();
    }
    const Located at = locate_target(*this, li);
    if (at.status == LinkStatus::Ok) return at.path;
    if (why) {
        if (at.status == LinkStatus::Missing && is_link_uri(li.path))
            *why = "linked object unavailable: " + at.why;
        else if (at.status == LinkStatus::Missing)
            *why = "linked file missing: " + li.path + " (not at the recorded path, not beside " +
                   filename() + ")" + (at.why.empty() ? std::string() : "; " + at.why);
        else
            *why = "linked file changed: " + at.path + " is " + std::to_string(at.size) +
                   " bytes, " + std::to_string(li.size) + " were linked";
    }
    return std::string();
}

std::vector<LinkCheck> File::verify_links(bool hash) const {
    std::vector<LinkCheck> out;
    for (const PtoObject& o : objects()) {
        LinkInfo li;
        if (!read_record(tags_for(o.uid), false, li)) continue;
        LinkCheck c;
        c.uid = o.uid;
        c.path = li.path;
        const Located at = locate_target(*this, li);
        c.status = at.status;
        c.resolved = at.path;
        c.why = at.why;
        if (c.status == LinkStatus::Ok && hash && !li.sha256.empty() &&
            sha256_file(at.path) != li.sha256)
            c.status = LinkStatus::HashChanged;
        out.push_back(c);
    }
    return out;
}

bool File::relink(std::uint64_t uid, const std::string& path, bool force) {
    Impl& m = *p_;
    m.err.clear();
    if (!m.writable) return m.fail("opened read-only");
    LinkInfo li;
    if (!read_record(tags_for(uid), false, li)) return m.fail("object " + std::to_string(uid) + " is not a link");
    const bool to_uri = is_link_uri(path);
    std::string local = path;
    if (to_uri) {
        std::string why;
        if (!fetch_uri(li, path, local, why)) return m.fail(why);
    }
    std::error_code ec;
    if (!detail::fs::is_regular_file(detail::fs::u8path(local), ec)) return m.fail(local + " is not a file");
    const std::uint64_t size = static_cast<std::uint64_t>(detail::fs::file_size(detail::fs::u8path(local), ec));
    const std::string sha = sha256_file(local);
    if (sha.empty()) return m.fail("cannot read " + local);
    if ((size != li.size || sha != li.sha256) && !force)
        return m.fail(path + " is not the linked file (" +
                      (size != li.size ? std::to_string(size) + " bytes, " + std::to_string(li.size) + " linked"
                                       : std::string("a different SHA-256")) +
                      "); relink with force to use it anyway");
    LinkInfo next;
    next.size = size;
    next.sha256 = sha;
    if (to_uri) {
        next.path = path;
    } else {
        next.path = recorded_path(detail::fs::absolute(local), container_dir(*this));
        next.mtime = detail::fs::mtime_of(detail::fs::u8path(local));
        // A file that replaces a URI target remembers where it came from.
        next.uri = is_link_uri(li.path) ? li.path : li.uri;
    }
    write_record(*this, uid, false, next);
    return true;
}

std::vector<LinkCandidate> File::find_link_candidates(std::uint64_t uid,
                                                      const std::string& root) const {
    std::vector<LinkCandidate> out;
    LinkInfo li;
    if (!read_record(tags_for(uid), false, li)) return out;
    const std::string want = target_name(li);
    std::vector<detail::fs::path> files;
    detail::fs::list_regular_files_tolerant(detail::fs::u8path(root), files);
    for (const detail::fs::path& p : files) {
        if (p.filename().string() != want) continue;
        std::error_code ec;
        LinkCandidate c;
        c.path = p.string();
        c.size = static_cast<std::uint64_t>(detail::fs::file_size(p, ec));
        c.size_matches = !ec && c.size == li.size;
        out.push_back(c);
    }
    std::stable_sort(out.begin(), out.end(), [](const LinkCandidate& a, const LinkCandidate& b) {
        if (a.size_matches != b.size_matches) return a.size_matches;
        return a.path < b.path;
    });
    return out;
}

bool File::pack(std::uint64_t uid) {
    Impl& m = *p_;
    m.err.clear();
    if (!m.writable) return m.fail("opened read-only");
    LinkInfo li;
    if (!read_record(tags_for(uid), false, li)) return m.fail("object " + std::to_string(uid) + " is not a link");
    std::string why;
    const std::string path = resolve_link(uid, &why);
    if (path.empty()) return m.fail(why);
    if (!li.sha256.empty() && sha256_file(path) != li.sha256)
        return m.fail("linked file changed: " + path + " has a different SHA-256 than was linked");
    Impl::Slot* s = m.find(uid);
    if (s == nullptr) return m.fail("no object with that uid");
    if (s->shared)
        return m.fail("object shares its Attachments element with others; compact() to a new file first");
    const PtoObject old = s->meta;
    const std::uint64_t old_at = s->elem_at;
    const std::uint64_t old_bytes = s->elem_bytes + s->slack_bytes;

    // The bytes go in first, under a fresh uid; only then does the link go and
    // the object take its uid back -- a failed copy leaves the link as it was.
    FileHandle in;
    if (!in.open(path, "rb")) return m.fail("cannot open " + path);
    const std::uint64_t n = li.size;
    const std::uint64_t made = m.emit_object(
            old.kind, old.encoding, old.name, n, 0,
            [&](FileHandle& out) {
                std::vector<unsigned char> chunk(1u << 20);
                std::uint64_t left = n;
                while (left > 0) {
                    const std::size_t take = static_cast<std::size_t>(left < chunk.size() ? left : chunk.size());
                    if (!in.read(chunk.data(), take)) return m.fail("could not read " + path);
                    if (!out.write(chunk.data(), take)) return m.fail("write failed");
                    left -= take;
                }
                return true;
            },
            old.media_type, old.rows, old.raw_size);
    if (made == 0) return false;
    for (std::size_t i = 0; i < m.slots.size(); i++)
        if (m.slots[i].meta.uid == uid) { m.slots.erase(m.slots.begin() + i); break; }
    m.release(old_at, old_bytes);
    Impl::Slot* fresh = m.find(made);
    fresh->meta.uid = uid;
    fresh->meta.description = old.description;
    Buf u;
    u.uint_elem_fixed(kFileUID, uid, kUidOctets);
    if (!m.f.at(fresh->att_size_at + kWideSize, u.b.data(), u.b.size())) return m.fail("write failed");
    m.dirty = true;
    write_record(*this, uid, true, li);
    return true;
}

bool File::pack_all() {
    for (const PtoObject& o : objects())
        if (is_link(o.uid) && !pack(o.uid)) return false;
    return true;
}

bool File::unpack(std::uint64_t uid, const std::string& to) {
    Impl& m = *p_;
    m.err.clear();
    if (!m.writable) return m.fail("opened read-only");
    LinkInfo li;
    if (!read_record(tags_for(uid), true, li))
        return m.fail("object " + std::to_string(uid) + " is not a packed link");
    const std::string dir = container_dir(*this);
    std::string dest = to;
    if (dest.empty() && is_link_uri(li.path))
        return m.fail("object " + std::to_string(uid) + " was packed from " + li.path +
                      "; unpack it to an explicit destination");
    if (dest.empty()) {
        const detail::fs::path r = detail::fs::u8path(li.path);
        dest = r.is_absolute() ? r.string() : (detail::fs::u8path(dir) / r).string();
    }
    std::error_code ec;
    if (detail::fs::exists(detail::fs::u8path(dest))) {
        const std::uint64_t size = static_cast<std::uint64_t>(detail::fs::file_size(detail::fs::u8path(dest), ec));
        if (size != li.size || sha256_file(dest) != li.sha256)
            return m.fail(dest + " exists and is not the packed file; unpack elsewhere");
    } else {
        const detail::fs::path parent = detail::fs::u8path(dest).parent_path();
        if (!parent.empty() && !detail::fs::create_directories(parent, ec))
            return m.fail("cannot create " + parent.string() + ": " + ec.message());
        if (!extract(uid, dest)) return false;
    }
    if (!update(uid, nullptr, 0)) return false;
    if (is_link_uri(li.path)) li.uri = li.path;
    li.path = recorded_path(detail::fs::absolute(dest), dir);
    li.mtime = detail::fs::mtime_of(detail::fs::u8path(dest));
    write_record(*this, uid, false, li);
    return true;
}
// --- bundling files ------------------------------------------------------------

namespace {

/// The extension, lowercased and without the dot. Empty when there is none.
std::string extension_of(const std::string& path) {
    std::string e = detail::fs::u8path(path).extension().string();
    if (!e.empty() && e[0] == '.') e.erase(0, 1);
    return detail::lowered(e);
}

/*!
 * \brief What a name alone says an object is.
 *
 * No photon format is in here. Those are recognised by their contents, which is
 * the only thing that tells four ".spc" flavours apart -- and which is why a
 * file that merely *ends* in ".raw" does not become a ConfoCor3 stream.
 */
struct ByExtension {
    const char* ext;
    const char* kind;
    const char* encoding;
    const char* media_type;
};
const ByExtension kByExtension[] = {
    {"csv",    "table",      "csv",    "text/csv"},
    {"tsv",    "table",      "tsv",    "text/tab-separated-values"},
    {"dstore", "table",      "dstore", "application/x-dstore"},
    {"npy",    "table",      "npy",    ""},
    {"png",    "image",      "png",    "image/png"},
    {"jpg",    "image",      "jpeg",   "image/jpeg"},
    {"jpeg",   "image",      "jpeg",   "image/jpeg"},
    {"tif",    "image",      "tiff",   "image/tiff"},
    {"tiff",   "image",      "tiff",   "image/tiff"},
    {"svg",    "image",      "svg",    "image/svg+xml"},
    {"pdf",    "attachment", "pdf",    "application/pdf"},
    {"txt",    "attachment", "text",   "text/plain"},
    {"log",    "attachment", "text",   "text/plain"},
    {"rst",    "attachment", "text",   "text/plain"},
    {"md",     "attachment", "text",   "text/markdown"},
    // Half a Becker & Hickl header, and the reason kPtoSidecarTag exists.
    {"set",    "attachment", "set",    "text/plain"},
    {"json",   "attachment", "json",   "application/json"},
    {"yaml",   "attachment", "yaml",   "application/yaml"},
    {"yml",    "attachment", "yaml",   "application/yaml"},
    {"xml",    "attachment", "xml",    "application/xml"},
    {"html",   "attachment", "html",   "text/html"},
    {"py",     "attachment", "python", "text/x-python"},
    {"ipynb",  "attachment", "json",   "application/json"},
    {"h5",     "attachment", "hdf5",   "application/x-hdf5"},
    {"hdf5",   "attachment", "hdf5",   "application/x-hdf5"},
    {"zip",    "attachment", "zip",    "application/zip"},
    {"gz",     "attachment", "gz",     "application/gzip"},
    {"pto",    "attachment", "pto",    "application/x-pto"},
};

}  // namespace

PtoFileType classify_by_extension(const std::string& path) {
    PtoFileType t;
    const std::string ext = extension_of(path);

    for (std::size_t i = 0; i < sizeof(kByExtension) / sizeof(kByExtension[0]); i++) {
        if (ext != kByExtension[i].ext) continue;
        t.kind = kByExtension[i].kind;
        t.encoding = kByExtension[i].encoding;
        t.media_type = kByExtension[i].media_type;
        return t;
    }

    // Carried, named, and left alone. An unrecognised encoding is an object a
    // reader skips, never a file it rejects.
    t.kind = "attachment";
    t.encoding = "raw";
    return t;
}

std::vector<PtoObject> pto_bundle_files(File& file,
                                        const std::vector<std::string>& paths,
                                        bool link_sidecars) {
    std::vector<PtoObject> made;

    // Path on disk, and what the object will be called. The two differ under a
    // directory, where the name carries the layout so disassemble can put it back.
    std::vector<std::pair<std::string, std::string>> work;
    for (std::size_t i = 0; i < paths.size(); i++) {
        std::error_code ec;
        const detail::fs::path here = detail::fs::u8path(paths[i]);
        if (!detail::fs::is_directory(here, ec)) {
            work.push_back(std::make_pair(paths[i], here.filename().string()));
            continue;
        }
        std::vector<detail::fs::path> found;
        detail::fs::list_regular_files(here, found, ec);
        // A walk that stops early would bundle some of the directory and say it
        // bundled the directory, which is the one outcome nobody could detect.
        if (ec) {
            throw std::runtime_error("cannot walk " + here.string() + ": " + ec.message());
        }
        // Sorted, so the same directory bundles to the same object order twice
        // running -- a container nobody can reproduce is a container nobody can
        // compare.
        std::sort(found.begin(), found.end());
        for (std::size_t k = 0; k < found.size(); k++) {
            std::error_code rel_ec;
            std::string rel =
                    detail::fs::relative(found[k], here, rel_ec).generic_string();
            if (rel_ec || rel.empty()) rel = found[k].filename().string();
            work.push_back(std::make_pair(found[k].string(), rel));
        }
    }

    for (std::size_t i = 0; i < work.size(); i++) {
        // A directory holding the container being written holds it while it is
        // being written, and a file cannot carry itself.
        std::error_code ec;
        if (detail::fs::equivalent(detail::fs::u8path(work[i].first),
                                        detail::fs::u8path(file.filename()), ec)) {
            continue;
        }
        const std::uint64_t uid = file.attach(work[i].first, work[i].second);
        if (uid == 0) return made;
        made.push_back(file.object(uid));
    }

    if (link_sidecars) {
        for (std::size_t i = 0; i < made.size(); i++) {
            const detail::fs::path sn = detail::fs::u8path(made[i].name);
            if (detail::lowered(sn.extension().string()) != ".set") continue;
            for (std::size_t k = 0; k < made.size(); k++) {
                if (made[k].uid == made[i].uid) continue;
                const detail::fs::path pn = detail::fs::u8path(made[k].name);
                if (detail::lowered(pn.extension().string()) != ".spc") continue;
                if (pn.parent_path() != sn.parent_path() || pn.stem() != sn.stem()) continue;
                pto_mark_sidecar(file, made[i].uid, made[k].uid);
                break;
            }
        }
    }
    return made;
}
}  // namespace pto

#undef fseek64
#undef ftell64
#undef open_file
#undef utf8_to_wide_path

