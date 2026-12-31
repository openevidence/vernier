#pragma once
#include <algorithm>
#include <array>
#include <cctype>
#include <cstdint>
#include <cstdio>
#include <climits>
#include <cstdlib>
#include <cstring>
#include <dlfcn.h>
#include <fstream>
#include <sys/stat.h>
#include <map>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace vernier {

// Detect local .sra files strictly on regular files (never blocking on FIFOs/pipes/dirs):
// matches .sra suffix (for regular files or missing paths so callers get crisp .sra errors) OR 8-byte "NCBI.sra" magic.
static inline bool is_sra_file_path(const std::string& path) {
    if (path.empty() || path == "-") return false;
    struct stat st{};
    const bool exists = (::stat(path.c_str(), &st) == 0);
    if (exists && !S_ISREG(st.st_mode)) return false;
    if (path.size() >= 4) {
        std::string ext = path.substr(path.size() - 4);
        for (char& c : ext) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
        if (ext == ".sra") return true;
    }
    if (!exists) return false;
    std::ifstream f(path, std::ios::binary);
    if (!f) return false;
    char hdr[8] = {0};
    f.read(hdr, 8);
    return f.gcount() == 8 && std::memcmp(hdr, "NCBI.sra", 8) == 0;
}

// A library this machine lacks says nothing about the input: kept apart from errors in the archive itself.
struct MissingDependency : std::runtime_error { using std::runtime_error::runtime_error; };

// Runtime dlopen() wrapper for libncbi-vdb (NCBI Public Domain).
struct VdbLib {
    using rc_t = uint32_t;
    using FnMakeRead = rc_t (*)(const void**, const void*);
    using FnRelease = rc_t (*)(const void*);
    using FnOpenDB = rc_t (*)(const void*, const void**, const void*, const char*, ...);
    using FnOpenTblMgr = rc_t (*)(const void*, const void**, const void*, const char*, ...);
    using FnOpenTblDB = rc_t (*)(const void*, const void**, const char*, ...);
    using FnCreateCurs = rc_t (*)(const void*, const void**);
    using FnCreateCachedCurs = rc_t (*)(const void*, const void**, size_t);
    using FnAddCol = rc_t (*)(const void*, uint32_t*, const char*, ...);
    using FnOpenCurs = rc_t (*)(const void*);
    using FnIdRange = rc_t (*)(const void*, uint32_t, int64_t*, uint64_t*);
    using FnCellDirect = rc_t (*)(const void*, int64_t, uint32_t, uint32_t*, const void**, uint32_t*, uint32_t*);

    void* handle = nullptr;
    std::string loaded_path;
    FnMakeRead VDBManagerMakeRead = nullptr;
    FnRelease VDBManagerRelease = nullptr;
    FnOpenDB VDBManagerOpenDBRead = nullptr;
    FnOpenTblMgr VDBManagerOpenTableRead = nullptr;
    FnRelease VDatabaseRelease = nullptr;
    FnOpenTblDB VDatabaseOpenTableRead = nullptr;
    FnRelease VTableRelease = nullptr;
    FnCreateCurs VTableCreateCursorRead = nullptr;
    FnCreateCachedCurs VTableCreateCachedCursorRead = nullptr;
    FnRelease VCursorRelease = nullptr;
    FnAddCol VCursorAddColumn = nullptr;
    FnOpenCurs VCursorOpen = nullptr;
    FnIdRange VCursorIdRange = nullptr;
    FnCellDirect VCursorCellDataDirect = nullptr;

    static std::mutex& open_mutex() {
        static std::mutex m;
        return m;
    }

    static std::string dirname_of(const std::string& p) {
        size_t pos = p.find_last_of("/\\");
        return (pos == std::string::npos) ? std::string() : p.substr(0, pos);
    }

    static const VdbLib& load() {
        static std::mutex init_mu;
        static VdbLib inst;

        std::lock_guard<std::mutex> lk(init_mu);
        // Re-check VERNIER_VDB_LIB if previously failed or env changed before first success
        if (inst.handle != nullptr) return inst;

        std::vector<std::string> candidates;
        if (const char* env_lib = std::getenv("VERNIER_VDB_LIB")) {
            if (env_lib[0]) candidates.emplace_back(env_lib);
        }
        // Check directory containing libvernier.so (for bundled shared libs)
        Dl_info dli;
        if (dladdr(reinterpret_cast<const void*>(&VdbLib::load), &dli) != 0 && dli.dli_fname) {
            std::string dir = dirname_of(dli.dli_fname);
            if (!dir.empty()) {
#ifdef __APPLE__
                candidates.push_back(dir + "/libncbi-vdb.3.dylib");
                candidates.push_back(dir + "/libncbi-vdb.dylib");
#else
                candidates.push_back(dir + "/libncbi-vdb.so.3");
                candidates.push_back(dir + "/libncbi-vdb.so");
#endif
            }
        }
        if (const char* cp = std::getenv("CONDA_PREFIX")) {
            if (cp[0]) {
                std::string cdir(cp);
#ifdef __APPLE__
                candidates.push_back(cdir + "/lib/libncbi-vdb.3.dylib");
                candidates.push_back(cdir + "/lib/libncbi-vdb.dylib");
#else
                candidates.push_back(cdir + "/lib/libncbi-vdb.so.3");
                candidates.push_back(cdir + "/lib/libncbi-vdb.so");
#endif
            }
        }
#ifdef __APPLE__
        candidates.push_back("libncbi-vdb.3.dylib");
        candidates.push_back("libncbi-vdb.dylib");
#else
        candidates.push_back("libncbi-vdb.so.3");
        candidates.push_back("libncbi-vdb.so");
#endif

        // If VERNIER_VDB_LIB is explicitly set to a path (including "NONE"/missing for testing),
        // fail cleanly if that explicit path cannot be loaded instead of silently falling back.
        const char* env_explicit = std::getenv("VERNIER_VDB_LIB");
        if (env_explicit && env_explicit[0]) {
            candidates.clear();
            candidates.emplace_back(env_explicit);
        }

        void* h = nullptr;
        std::string last_dlerr;
        std::string used_name;
        for (const auto& cand : candidates) {
            dlerror();
            h = dlopen(cand.c_str(), RTLD_NOW | RTLD_LOCAL);
            if (h) { used_name = cand; break; }
            const char* e = dlerror();
            if (e) last_dlerr = e;
        }
        if (!h) {
            std::string init_err =
                "Direct .sra reading requires optional NCBI libncbi-vdb (Public Domain), which could not be loaded (" +
                (last_dlerr.empty() ? std::string("library not found") : last_dlerr) +
                "). Install ncbi-vdb (e.g. `conda install -c bioconda ncbi-vdb` or `apt install libncbi-vdb-dev`) "
                "or set VERNIER_VDB_LIB=/path/to/libncbi-vdb.so.3 (or unpack to FASTQ with fasterq-dump).";
            throw MissingDependency(init_err);
        }

        auto load_sym = [&](const char* name) -> void* {
            dlerror();
            void* s = dlsym(h, name);
            if (!s) {
                dlclose(h);
                throw std::runtime_error(
                    std::string("Loaded libncbi-vdb (") + used_name + ") is missing required symbol: " + name
                );
            }
            return s;
        };

        inst.VDBManagerMakeRead = reinterpret_cast<FnMakeRead>(load_sym("VDBManagerMakeRead"));
        inst.VDBManagerRelease = reinterpret_cast<FnRelease>(load_sym("VDBManagerRelease"));
        inst.VDBManagerOpenDBRead = reinterpret_cast<FnOpenDB>(load_sym("VDBManagerOpenDBRead"));
        inst.VDBManagerOpenTableRead = reinterpret_cast<FnOpenTblMgr>(load_sym("VDBManagerOpenTableRead"));
        inst.VDatabaseRelease = reinterpret_cast<FnRelease>(load_sym("VDatabaseRelease"));
        inst.VDatabaseOpenTableRead = reinterpret_cast<FnOpenTblDB>(load_sym("VDatabaseOpenTableRead"));
        inst.VTableRelease = reinterpret_cast<FnRelease>(load_sym("VTableRelease"));
        inst.VTableCreateCursorRead = reinterpret_cast<FnCreateCurs>(load_sym("VTableCreateCursorRead"));
        // Optional cached cursor (present in all VDB 2.x/3.x)
        inst.VTableCreateCachedCursorRead = reinterpret_cast<FnCreateCachedCurs>(dlsym(h, "VTableCreateCachedCursorRead"));
        inst.VCursorRelease = reinterpret_cast<FnRelease>(load_sym("VCursorRelease"));
        inst.VCursorAddColumn = reinterpret_cast<FnAddCol>(load_sym("VCursorAddColumn"));
        inst.VCursorOpen = reinterpret_cast<FnOpenCurs>(load_sym("VCursorOpen"));
        inst.VCursorIdRange = reinterpret_cast<FnIdRange>(load_sym("VCursorIdRange"));
        inst.VCursorCellDataDirect = reinterpret_cast<FnCellDirect>(load_sym("VCursorCellDataDirect"));
        inst.handle = h;
        inst.loaded_path = used_name;
        return inst;
    }
};

struct SraSegmentInfo {
    uint32_t seg_idx = 0;
    uint32_t median_len = 0;
    uint8_t read_type = 0; // bit 0: 0=TECHNICAL, 1=BIOLOGICAL
};

struct SraLayout {
    int64_t first_row = 1;
    uint64_t num_spots = 0;
    bool is_paired = false;
    bool has_quality = false;
    bool has_read_start = false;
    bool has_read_len = false;
    bool has_read_type = false;
    std::vector<SraSegmentInfo> segments;
    // A spot holds one long molecule read again and again (PacBio subreads, with the adapters between them): more than the two
    // mates and two indexes of a short-read machine. A pilot takes the longest read of each spot, and there are no mates.
    bool passes = false;
    // The two reads that a spot is handed on as. Some kits write the cell in several segments: they are handed on as one read, one
    // after another, each cut or filled with N to its width so that what follows keeps its place (width 0: as it is).
    struct Piece { int seg = 0, width = 0; };
    std::array<std::vector<Piece>, 2> read;

    // "0:8,2:28|3:0": segment:width, segment:width | segment:width
    void choose(const std::string& text) {
        std::array<std::vector<Piece>, 2> r; size_t which = 0; Piece p; char sep = ',';
        std::istringstream in(text);
        while (in && (sep == ',' || sep == '|')) {
            char colon = 0;
            if (!(in >> p.seg >> colon >> p.width) || colon != ':' || p.seg < 0 || p.width < 0) throw std::runtime_error("Unreadable choice of segments: " + text);
            r[which].push_back(p);
            if (!(in >> sep)) break;
            if (sep != ',' && sep != '|') throw std::runtime_error("Unreadable choice of segments: " + text);
            if (sep == '|' && ++which > 1) throw std::runtime_error("Unreadable choice of segments: " + text);
        }
        in >> std::ws;
        if (!in.eof() || r[0].empty() || r[1].empty()) throw std::runtime_error("Unreadable choice of segments: " + text);
        for (const auto& v : r) for (const Piece& q : v) if (std::none_of(segments.begin(), segments.end(), [&](const SraSegmentInfo& s) { return int(s.seg_idx) == q.seg; })) throw std::runtime_error("The archive has no segment " + std::to_string(q.seg));
        read = std::move(r); is_paired = true;
    }
};

// Thread-local RAII VDB cursor. Open/close is serialized via VdbLib::open_mutex();
// row reads via VCursorCellDataDirect are lock-free across independent per-thread cursors.
struct SraCursor {
    const VdbLib* vdb = nullptr;
    const void* mgr = nullptr;
    const void* db = nullptr;
    const void* tbl = nullptr;
    const void* curs = nullptr;

    uint32_t col_read = 0;
    uint32_t col_rstart = 0;
    uint32_t col_rlen = 0;
    uint32_t col_rtype = 0;
    uint32_t col_qual = 0;

    bool has_rstart = false;
    bool has_rlen = false;
    bool has_rtype = false;
    bool has_qual = false;
    int64_t first_row = 1;
    uint64_t num_spots = 0;
    std::array<std::vector<SraLayout::Piece>, 2> read{{{{0, 0}}, {}}};       // see SraLayout

    SraCursor() = default;
    SraCursor(const SraCursor&) = delete;
    SraCursor& operator=(const SraCursor&) = delete;

    void close() noexcept {
        if (vdb) {
            std::lock_guard<std::mutex> lk(VdbLib::open_mutex());
            close_unlocked();
        } else {
            reset_meta();
        }
    }

    ~SraCursor() { close(); }

    void open(const std::string& path, const SraLayout& lay, bool need_qual, size_t cache_bytes = 16ULL * 1024ULL * 1024ULL) {
        open(path, need_qual, true, cache_bytes); read = lay.read;
    }
    void open(const std::string& path, bool need_qual, bool need_meta, size_t cache_bytes = 16ULL * 1024ULL * 1024ULL) {
        close();
        struct stat st{};
        if (::stat(path.c_str(), &st) != 0) {
            throw std::runtime_error("Cannot open .sra file (does not exist or unreadable): " + path);
        }
        if (!S_ISREG(st.st_mode)) {
            throw std::runtime_error("Cannot open .sra path (not a regular file): " + path);
        }
        const VdbLib& lib = VdbLib::load();
        std::lock_guard<std::mutex> lk(VdbLib::open_mutex());
        vdb = &lib;
        if (lib.VDBManagerMakeRead(&mgr, nullptr) != 0 || !mgr) {
            vdb = nullptr;
            throw std::runtime_error("libncbi-vdb: VDBManagerMakeRead failed");
        }
        std::string open_path = path;
#if !defined(_WIN32)
        if (char* rp_buf = ::realpath(path.c_str(), nullptr)) {
            open_path.assign(rp_buf);
            std::free(rp_buf);
        }
#endif
        VdbLib::rc_t rc_db = lib.VDBManagerOpenDBRead(mgr, &db, nullptr, "%s", open_path.c_str());
        if (rc_db == 0 && db) {
            VdbLib::rc_t rc_seq = lib.VDatabaseOpenTableRead(db, &tbl, "SEQUENCE");
            if (rc_seq != 0 || !tbl) {
                if (db) { lib.VDatabaseRelease(db); db = nullptr; }
                if (mgr) { lib.VDBManagerRelease(mgr); mgr = nullptr; }
                vdb = nullptr;
                char hbuf[32]; std::snprintf(hbuf, sizeof(hbuf), "0x%08x", rc_seq);
                throw std::runtime_error("libncbi-vdb: cannot open SEQUENCE table in .sra archive (rc=" + std::string(hbuf) + "): " + open_path);
            }
        } else {
            db = nullptr;
            VdbLib::rc_t rc_tbl = lib.VDBManagerOpenTableRead(mgr, &tbl, nullptr, "%s", open_path.c_str());
            if (rc_tbl != 0 || !tbl) {
                if (mgr) { lib.VDBManagerRelease(mgr); mgr = nullptr; }
                vdb = nullptr;
                char hbuf[64]; std::snprintf(hbuf, sizeof(hbuf), "rc_db=0x%08x, rc_tbl=0x%08x", rc_db, rc_tbl);
                throw std::runtime_error(
                    "libncbi-vdb: cannot open .sra archive (" + std::string(hbuf) +
                    "; for alignment-sorted cSRA ensure /etc/ncbi/default.kfg or VDB_CONFIG is configured): " + open_path
                );
            }
        }

        VdbLib::rc_t rc_c = lib.VTableCreateCachedCursorRead
            ? lib.VTableCreateCachedCursorRead(tbl, &curs, cache_bytes)
            : lib.VTableCreateCursorRead(tbl, &curs);
        if (rc_c != 0 || !curs) {
            if (tbl) { lib.VTableRelease(tbl); tbl = nullptr; }
            if (db)  { lib.VDatabaseRelease(db); db = nullptr; }
            if (mgr) { lib.VDBManagerRelease(mgr); mgr = nullptr; }
            vdb = nullptr;
            throw std::runtime_error("libncbi-vdb: VTableCreateCursorRead failed for: " + path);
        }

        if (lib.VCursorAddColumn(curs, &col_read, "(INSDC:dna:text)READ") != 0) {
            if (lib.VCursorAddColumn(curs, &col_read, "READ") != 0) {
                close_unlocked();
                throw std::runtime_error("libncbi-vdb: SEQUENCE table missing READ column in: " + path);
            }
        }
        if (need_meta) {
            if (lib.VCursorAddColumn(curs, &col_rstart, "READ_START") == 0) has_rstart = true;
            if (lib.VCursorAddColumn(curs, &col_rlen, "READ_LEN") == 0) has_rlen = true;
            if (lib.VCursorAddColumn(curs, &col_rtype, "READ_TYPE") == 0) has_rtype = true;
        }
        if (need_qual) {
            if (lib.VCursorAddColumn(curs, &col_qual, "(INSDC:quality:text:phred_33)QUALITY") == 0) {
                has_qual = true;
            }
        }
        if (lib.VCursorOpen(curs) != 0) {
            close_unlocked();
            throw std::runtime_error("libncbi-vdb: VCursorOpen failed for: " + path);
        }
        int64_t fr = 1;
        uint64_t cnt = 0;
        if (lib.VCursorIdRange(curs, col_read, &fr, &cnt) != 0) {
            close_unlocked();
            throw std::runtime_error("libncbi-vdb: VCursorIdRange failed for: " + path);
        }
        first_row = fr;
        num_spots = cnt;
    }

    // The bases of all segments of a spot, by segment.
    bool read_segments(int64_t row_id, std::vector<std::string>& s) const {
        auto cell = [&](uint32_t col, uint32_t bits, const void*& at, uint32_t& n) {
            uint32_t eb = 0, off = 0; const void* b = nullptr;
            if (vdb->VCursorCellDataDirect(curs, row_id, col, &eb, &b, &off, &n) != 0) return false;
            if (n == 0) return true;                                         // a spot without bases
            if (!b || (off & 7u) != 0 || eb != bits) return false;
            at = static_cast<const uint8_t*>(b) + (off >> 3); return true;
        };
        const void *bases = nullptr, *starts = nullptr, *lens = nullptr; uint32_t n = 0, n_starts = 0, n_lens = 0;
        s.clear();
        if (!cell(col_read, 8, bases, n)) return false;
        const char* r = static_cast<const char*>(bases);
        if (!has_rstart || !has_rlen) s.emplace_back(r, n);
        else {
            if (!cell(col_rstart, 32, starts, n_starts) || !cell(col_rlen, 32, lens, n_lens)) return false;
            const int32_t* a = static_cast<const int32_t*>(starts); const uint32_t* l = static_cast<const uint32_t*>(lens);
            for (uint32_t k = 0; k < std::min(n_starts, n_lens); ++k)
                if (a[k] >= 0 && uint64_t(a[k]) + l[k] <= n) s.emplace_back(r + a[k], l[k]); else s.emplace_back();
        }
        for (auto& x : s) for (char& c : x) if (c >= 'a' && c <= 'z') c = char(c - 'a' + 'A');
        return true;
    }

    // Reads `r0` and `r1` of the layout (0 or 1; -1: none) from 1-based VDB row `row_id` into s0/q0 and s1/q1.
    // Uppercases bases identically to GzFastqReader; handles both standard .sra and SRA-lite gracefully.
    bool read_spot(
        int64_t row_id,
        int r0,
        int r1,
        bool want_q0,
        bool want_q1,
        std::string& s0,
        std::string& q0,
        std::string& s1,
        std::string& q1
    ) const {
        uint32_t eb = 0, boff = 0, read_len_tot = 0;
        const void* read_base = nullptr;
        if (vdb->VCursorCellDataDirect(curs, row_id, col_read, &eb, &read_base, &boff, &read_len_tot) != 0) {
            return false;
        }
        if (read_len_tot == 0) {                                             // a spot without bases
            for (std::string* x : {&s0, &q0, &s1, &q1}) x->clear();
            return true;
        }
        if (!read_base || (boff & 7u) != 0 || eb != 8u) return false;
        const char* rptr = reinterpret_cast<const char*>(static_cast<const uint8_t*>(read_base) + (boff >> 3));

        const char* qptr = nullptr;
        uint32_t qual_len_tot = 0;
        if (has_qual && (want_q0 || want_q1)) {
            const void* qb = nullptr;
            uint32_t qeb = 0, qboff = 0;
            if (vdb->VCursorCellDataDirect(curs, row_id, col_qual, &qeb, &qb, &qboff, &qual_len_tot) == 0 &&
                qb && (qboff & 7u) == 0 && qeb == 8u) {
                qptr = reinterpret_cast<const char*>(static_cast<const uint8_t*>(qb) + (qboff >> 3));
            }
        }

        auto assign_upper = [](std::string& dst, const char* src, size_t n) {
            dst.resize(n);
            for (size_t i = 0; i < n; ++i) {
                unsigned char uc = static_cast<unsigned char>(src[i]);
                if (uc >= 'a' && uc <= 'z') uc = static_cast<unsigned char>(uc - ('a' - 'A'));
                dst[i] = static_cast<char>(uc);
            }
        };

        if (!has_rstart || !has_rlen) {
            assign_upper(s0, rptr, read_len_tot);
            if (want_q0 && qptr && qual_len_tot >= read_len_tot) q0.assign(qptr, read_len_tot);
            else q0.clear();
            s1.clear();
            q1.clear();
            return true;
        }

        const void* rsb = nullptr;
        const void* rlb = nullptr;
        uint32_t rseb = 0, rsboff = 0, n_rs = 0;
        uint32_t rleb = 0, rlboff = 0, n_rl = 0;
        if (vdb->VCursorCellDataDirect(curs, row_id, col_rstart, &rseb, &rsb, &rsboff, &n_rs) != 0 ||
            vdb->VCursorCellDataDirect(curs, row_id, col_rlen, &rleb, &rlb, &rlboff, &n_rl) != 0) {
            return false;
        }
        if (!rsb || !rlb || (rsboff & 7u) != 0 || (rlboff & 7u) != 0 || rseb != 32u || rleb != 32u) return false;
        const int32_t* rs = reinterpret_cast<const int32_t*>(static_cast<const uint8_t*>(rsb) + (rsboff >> 3));
        const uint32_t* rl = reinterpret_cast<const uint32_t*>(static_cast<const uint8_t*>(rlb) + (rlboff >> 3));
        const uint32_t n_seg = std::min(n_rs, n_rl);

        auto extract_one = [&](int si, bool want_q, std::string& ds, std::string& dq) {
            ds.clear();
            dq.clear();
            if (si < 0 || static_cast<uint32_t>(si) >= n_seg) return;
            int32_t st = rs[si];
            uint32_t ln = rl[si];
            if (st < 0 || ln == 0 || static_cast<uint64_t>(st) + static_cast<uint64_t>(ln) > read_len_tot) return;
            assign_upper(ds, rptr + st, ln);
            if (want_q && qptr && static_cast<uint64_t>(st) + static_cast<uint64_t>(ln) <= qual_len_tot) {
                dq.assign(qptr + st, ln);
            }
        };

        auto extract = [&](int which, bool want_q, std::string& ds, std::string& dq) {
            ds.clear(); dq.clear();
            if (which < 0) return;
            const auto& pieces = read[size_t(which)];
            if (pieces.size() == 1) { extract_one(pieces[0].seg, want_q, ds, dq); return; }
            std::string s, q;
            for (const auto& p : pieces) {
                extract_one(p.seg, want_q, s, q);
                if (s.empty()) { ds.clear(); dq.clear(); return; }           // without one piece the others name no cell
                if (q.size() != s.size()) q.assign(s.size(), '!');
                if (p.width > 0) { s.resize(size_t(p.width), 'N'); q.resize(size_t(p.width), '!'); }
                ds += s; dq += q;
            }
            if (!want_q || !qptr) dq.clear();
        };

        extract(r0, want_q0, s0, q0);
        extract(r1, want_q1, s1, q1);
        return true;
    }

private:
    void reset_meta() noexcept {
        col_read = col_rstart = col_rlen = col_rtype = col_qual = 0;
        has_rstart = has_rlen = has_rtype = has_qual = false;
        first_row = 1;
        num_spots = 0;
    }
    void close_unlocked() noexcept {
        if (vdb) {
            if (curs) { vdb->VCursorRelease(curs); curs = nullptr; }
            if (tbl)  { vdb->VTableRelease(tbl); tbl = nullptr; }
            if (db)   { vdb->VDatabaseRelease(db); db = nullptr; }
            if (mgr)  { vdb->VDBManagerRelease(mgr); mgr = nullptr; }
            vdb = nullptr;
        }
        reset_meta();
    }
};

// A local .sra archive's spot count, segments and quality availability. Its two longest segments are handed on unless a layout
// chooses otherwise: depositors label indexes "biological" and barcodes "technical" as they please, so labels are not used.
static inline SraLayout inspect_sra_layout(const std::string& path) {
    SraCursor cur;
    cur.open(path, /*need_qual=*/true, /*need_meta=*/true, 4ULL * 1024ULL * 1024ULL);

    SraLayout lay;
    lay.first_row = cur.first_row;
    lay.num_spots = cur.num_spots;
    lay.has_quality = cur.has_qual;
    lay.has_read_start = cur.has_rstart;
    lay.has_read_len = cur.has_rlen;
    lay.has_read_type = cur.has_rtype;

    lay.read[0] = {{0, 0}};
    if (cur.num_spots == 0 || !cur.has_rstart || !cur.has_rlen) return lay;

    const uint64_t sample_n = std::min<uint64_t>(cur.num_spots, 1000ULL);
    std::vector<std::vector<uint32_t>> seg_lens;
    std::vector<uint8_t> seg_types;
    constexpr uint32_t MATES_AND_INDEXES = 4;
    for (uint64_t i = 0; i < sample_n; ++i) {
        int64_t rid = cur.first_row + static_cast<int64_t>(i);
        const void* rlb = nullptr;
        uint32_t eb = 0, boff = 0, n_rl = 0;
        if (cur.vdb->VCursorCellDataDirect(cur.curs, rid, cur.col_rlen, &eb, &rlb, &boff, &n_rl) != 0 || n_rl == 0) continue;
        if (!rlb || (boff & 7u) != 0 || eb != 32u) continue;
        const uint32_t* rl = reinterpret_cast<const uint32_t*>(static_cast<const uint8_t*>(rlb) + (boff >> 3));
        const uint8_t* rt = nullptr;
        uint32_t n_rt = 0;
        if (cur.has_rtype) {
            const void* rtb = nullptr;
            uint32_t teb = 0, tboff = 0;
            if (cur.vdb->VCursorCellDataDirect(cur.curs, rid, cur.col_rtype, &teb, &rtb, &tboff, &n_rt) == 0 &&
                rtb && (tboff & 7u) == 0 && teb == 8u) {
                rt = static_cast<const uint8_t*>(rtb) + (tboff >> 3);
            }
        }
        lay.passes |= n_rl > MATES_AND_INDEXES;
        if (seg_lens.size() < n_rl) {
            seg_lens.resize(n_rl);
            seg_types.resize(n_rl, 1);
        }
        for (uint32_t k = 0; k < n_rl; ++k) {
            seg_lens[k].push_back(rl[k]);
            if (rt && k < n_rt) seg_types[k] = static_cast<uint8_t>(rt[k] & 1u);
        }
    }

    std::vector<SraSegmentInfo> active;
    for (size_t k = 0; k < seg_lens.size(); ++k) {
        if (seg_lens[k].empty()) continue;
        auto& v = seg_lens[k];
        std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end());
        uint32_t med = v[v.size() / 2];
        SraSegmentInfo info{static_cast<uint32_t>(k), med, seg_types[k]};
        lay.segments.push_back(info);
        if (med > 0) active.push_back(info);
    }

    std::stable_sort(active.begin(), active.end(), [](const SraSegmentInfo& a, const SraSegmentInfo& b) { return a.median_len > b.median_len; });
    if (active.size() > 2) active.resize(2);
    std::sort(active.begin(), active.end(), [](const SraSegmentInfo& a, const SraSegmentInfo& b) { return a.seg_idx < b.seg_idx; });
    lay.is_paired = active.size() == 2 && !lay.passes;
    if (lay.passes) active.clear();
    for (size_t k = 0; k < active.size(); ++k) lay.read[k] = {{int(active[k].seg_idx), 0}};
    return lay;
}

} // namespace vernier
