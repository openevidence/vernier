#pragma once

#include <algorithm>
#include <cctype>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <mutex>
#include <stdexcept>
#include <string>
#include <unistd.h>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>
#include <zlib.h>

#include "vernier_core.hpp"

namespace vernier {

struct SamStageRec {
    std::string qname;
    uint16_t flag = 0;
    uint32_t chrom_idx = 0;
    uint32_t pos0 = 0;
    uint8_t mapq = 0;
    uint16_t nh = 1;
    char re_tag = 'I';
    char xs_tag = 0;
    std::vector<std::pair<int, char>> cigar;
    std::string seq;
    std::string qual;
    std::string raw_cb;
    std::string raw_umi;
    std::vector<uint32_t> genes;
};

class SamStageFile {
    std::string path_;
    FILE* fp_ = nullptr;
    uint64_t n_recs_ = 0;

    static void wr_bytes(FILE* f, const void* p, size_t n) {
        if (n > 0 && std::fwrite(p, 1, n, f) != n) throw std::runtime_error("Failed writing SAM staging file");
    }
    static bool rd_bytes(FILE* f, void* p, size_t n) {
        return n == 0 || std::fread(p, 1, n, f) == n;
    }
    template<typename T>
    static void wr_pod(FILE* f, const T& v) { wr_bytes(f, &v, sizeof(T)); }
    template<typename T>
    static bool rd_pod(FILE* f, T& v) { return rd_bytes(f, &v, sizeof(T)); }

public:
    SamStageFile() = default;
    ~SamStageFile() { cleanup(); }
    SamStageFile(const SamStageFile&) = delete;
    SamStageFile& operator=(const SamStageFile&) = delete;

    void open_for_write(const std::string& out_path) {
        cleanup();
        FILE* dst_chk = std::fopen(out_path.c_str(), "wb");
        if (!dst_chk) throw std::runtime_error("Cannot open SAM/BAM output path: " + out_path);
        std::fclose(dst_chk);
        const char* td = std::getenv("TMPDIR");
        std::string dir = (td && td[0]) ? std::string(td) : std::string("/tmp");
        size_t sl = out_path.find_last_of("/\\");
        if (sl != std::string::npos) dir = out_path.substr(0, sl);
        path_ = dir + "/.vernier_sam_stage_" + std::to_string(getpid()) + "_" +
                std::to_string(reinterpret_cast<uintptr_t>(this)) + ".bin";
        fp_ = std::fopen(path_.c_str(), "wb");
        if (!fp_) {
            dir = (td && td[0]) ? std::string(td) : std::string("/tmp");
            path_ = dir + "/.vernier_sam_stage_" + std::to_string(getpid()) + "_" +
                    std::to_string(reinterpret_cast<uintptr_t>(this)) + ".bin";
            fp_ = std::fopen(path_.c_str(), "wb");
        }
        if (!fp_) throw std::runtime_error("Cannot open temporary SAM staging file: " + path_);
        n_recs_ = 0;
    }

    static void pack_record(std::string& dst, const SamStageRec& r) {
        auto app = [&](const void* p, size_t n) {
            if (n > 0) dst.append(reinterpret_cast<const char*>(p), n);
        };
        auto app_str = [&](const std::string& s) {
            uint32_t n = static_cast<uint32_t>(s.size());
            app(&n, sizeof(n));
            app(s.data(), n);
        };
        app_str(r.qname);
        app(&r.flag, sizeof(r.flag));
        app(&r.chrom_idx, sizeof(r.chrom_idx));
        app(&r.pos0, sizeof(r.pos0));
        app(&r.mapq, sizeof(r.mapq));
        app(&r.nh, sizeof(r.nh));
        app(&r.re_tag, sizeof(r.re_tag));
        app(&r.xs_tag, sizeof(r.xs_tag));
        uint32_t nc = static_cast<uint32_t>(r.cigar.size());
        app(&nc, sizeof(nc));
        for (const auto& op : r.cigar) {
            int32_t len = static_cast<int32_t>(op.first);
            char c = op.second;
            app(&len, sizeof(len));
            app(&c, sizeof(c));
        }
        app_str(r.seq);
        app_str(r.qual);
        app_str(r.raw_cb);
        app_str(r.raw_umi);
        uint32_t ng = static_cast<uint32_t>(r.genes.size());
        app(&ng, sizeof(ng));
        if (ng > 0) app(r.genes.data(), size_t(ng) * sizeof(uint32_t));
    }

    void append_blob(const std::string& blob, uint64_t count) {
        if (!fp_ || blob.empty()) return;
        wr_bytes(fp_, blob.data(), blob.size());
        n_recs_ += count;
    }

    void close_writer() {
        if (fp_) { std::fclose(fp_); fp_ = nullptr; }
    }

    uint64_t count() const { return n_recs_; }

    template<class Fn>
    void stream_read(Fn&& fn) {
        close_writer();
        if (path_.empty() || n_recs_ == 0) return;
        FILE* rf = std::fopen(path_.c_str(), "rb");
        if (!rf) throw std::runtime_error("Cannot reopen SAM staging file: " + path_);
        try {
            SamStageRec r;
            auto rd_str = [&](std::string& s) {
                uint32_t n = 0;
                if (!rd_pod(rf, n)) throw std::runtime_error("Truncated SAM staging file");
                s.resize(n);
                if (n > 0 && !rd_bytes(rf, s.data(), n)) throw std::runtime_error("Truncated SAM staging string");
            };
            for (uint64_t i = 0; i < n_recs_; ++i) {
                rd_str(r.qname);
                if (!rd_pod(rf, r.flag) || !rd_pod(rf, r.chrom_idx) || !rd_pod(rf, r.pos0) ||
                    !rd_pod(rf, r.mapq) || !rd_pod(rf, r.nh) || !rd_pod(rf, r.re_tag) || !rd_pod(rf, r.xs_tag))
                    throw std::runtime_error("Truncated SAM staging record");
                uint32_t nc = 0;
                if (!rd_pod(rf, nc)) throw std::runtime_error("Truncated SAM staging cigar count");
                r.cigar.resize(nc);
                for (uint32_t j = 0; j < nc; ++j) {
                    int32_t len = 0; char c = 'M';
                    if (!rd_pod(rf, len) || !rd_pod(rf, c)) throw std::runtime_error("Truncated SAM staging cigar");
                    r.cigar[j] = {static_cast<int>(len), c};
                }
                rd_str(r.seq);
                rd_str(r.qual);
                rd_str(r.raw_cb);
                rd_str(r.raw_umi);
                uint32_t ng = 0;
                if (!rd_pod(rf, ng)) throw std::runtime_error("Truncated SAM staging genes");
                r.genes.resize(ng);
                if (ng > 0 && !rd_bytes(rf, r.genes.data(), size_t(ng) * sizeof(uint32_t)))
                    throw std::runtime_error("Truncated SAM staging gene list");
                fn(r);
            }
        } catch (...) {
            std::fclose(rf);
            throw;
        }
        std::fclose(rf);
    }

    void cleanup() {
        close_writer();
        if (!path_.empty()) {
            std::remove(path_.c_str());
            path_.clear();
        }
        n_recs_ = 0;
    }
};

class BgzfWriter {
    FILE* fp_ = nullptr;
    std::vector<uint8_t> raw_;
    std::vector<uint8_t> comp_;
    static constexpr size_t MAX_BLOCK = 65280U;

    void flush_block() {
        if (raw_.empty()) return;
        z_stream zs{};
        if (deflateInit2(&zs, Z_DEFAULT_COMPRESSION, Z_DEFLATED, -15, 8, Z_DEFAULT_STRATEGY) != Z_OK) {
            throw std::runtime_error("BGZF deflateInit2 failed");
        }
        uLong bound = deflateBound(&zs, static_cast<uLong>(raw_.size()));
        comp_.resize(std::max<size_t>(size_t(bound) + 32, 65536U));
        zs.next_in = raw_.data();
        zs.avail_in = static_cast<uInt>(raw_.size());
        zs.next_out = comp_.data();
        zs.avail_out = static_cast<uInt>(comp_.size());
        int rc = deflate(&zs, Z_FINISH);
        size_t csize = zs.total_out;
        deflateEnd(&zs);
        if (rc != Z_STREAM_END) throw std::runtime_error("BGZF deflate failed");
        size_t bsize_total = 18U + csize + 8U;
        if (bsize_total > 65536U) throw std::runtime_error("BGZF block overflow");
        uint16_t bsize = static_cast<uint16_t>(bsize_total - 1U);
        uint8_t hdr[18] = {
            31, 139, 8, 4, 0, 0, 0, 0, 0, 255,
            6, 0, 'B', 'C', 2, 0,
            static_cast<uint8_t>(bsize & 0xFFU),
            static_cast<uint8_t>((bsize >> 8) & 0xFFU)
        };
        uint32_t crc = static_cast<uint32_t>(crc32(0L, raw_.data(), static_cast<uInt>(raw_.size())));
        uint32_t isize = static_cast<uint32_t>(raw_.size());
        uint8_t trl[8] = {
            static_cast<uint8_t>(crc & 0xFFU),
            static_cast<uint8_t>((crc >> 8) & 0xFFU),
            static_cast<uint8_t>((crc >> 16) & 0xFFU),
            static_cast<uint8_t>((crc >> 24) & 0xFFU),
            static_cast<uint8_t>(isize & 0xFFU),
            static_cast<uint8_t>((isize >> 8) & 0xFFU),
            static_cast<uint8_t>((isize >> 16) & 0xFFU),
            static_cast<uint8_t>((isize >> 24) & 0xFFU)
        };
        if (std::fwrite(hdr, 1, 18, fp_) != 18 ||
            std::fwrite(comp_.data(), 1, csize, fp_) != csize ||
            std::fwrite(trl, 1, 8, fp_) != 8) {
            throw std::runtime_error("BGZF write error");
        }
        raw_.clear();
    }

public:
    explicit BgzfWriter(const std::string& path) {
        fp_ = std::fopen(path.c_str(), "wb");
        if (!fp_) throw std::runtime_error("Cannot open BAM output path: " + path);
        raw_.reserve(MAX_BLOCK);
    }
    ~BgzfWriter() {
        try { close(); } catch (...) {}
    }
    BgzfWriter(const BgzfWriter&) = delete;
    BgzfWriter& operator=(const BgzfWriter&) = delete;

    void write(const void* data, size_t n) {
        const auto* p = reinterpret_cast<const uint8_t*>(data);
        while (n > 0) {
            size_t room = MAX_BLOCK - raw_.size();
            size_t take = std::min(n, room);
            raw_.insert(raw_.end(), p, p + take);
            p += take;
            n -= take;
            if (raw_.size() == MAX_BLOCK) flush_block();
        }
    }
    void write_u32(uint32_t v) {
        uint8_t b[4] = {
            static_cast<uint8_t>(v & 0xFFU), static_cast<uint8_t>((v >> 8) & 0xFFU),
            static_cast<uint8_t>((v >> 16) & 0xFFU), static_cast<uint8_t>((v >> 24) & 0xFFU)
        };
        write(b, 4);
    }
    void write_i32(int32_t v) { write_u32(static_cast<uint32_t>(v)); }

    void close() {
        if (!fp_) return;
        flush_block();
        // Mandatory 28-byte BGZF EOF marker per SAMv1 specification
        static constexpr uint8_t EOF_BLK[28] = {
            0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff,
            0x06, 0x00, 0x42, 0x43, 0x02, 0x00, 0x1b, 0x00, 0x03, 0x00,
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00
        };
        bool ok = (std::fwrite(EOF_BLK, 1, 28, fp_) == 28);
        int crc = std::fclose(fp_);
        fp_ = nullptr;
        if (!ok || crc != 0) throw std::runtime_error("BGZF close/EOF write failed");
    }
};

static inline bool sam_path_is_bam(const std::string& p) {
    if (p.size() < 4) return false;
    std::string ext = p.substr(p.size() - 4);
    for (char& c : ext) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return ext == ".bam";
}

static inline uint8_t bam_base_code(char c) {
    switch (c) {
        case '=': return 0;
        case 'A': case 'a': return 1;
        case 'C': case 'c': return 2;
        case 'M': case 'm': return 3;
        case 'G': case 'g': return 4;
        case 'R': case 'r': return 5;
        case 'S': case 's': return 6;
        case 'V': case 'v': return 7;
        case 'T': case 't': return 8;
        case 'W': case 'w': return 9;
        case 'Y': case 'y': return 10;
        case 'H': case 'h': return 11;
        case 'K': case 'k': return 12;
        case 'D': case 'd': return 13;
        case 'B': case 'b': return 14;
        default: return 15;
    }
}

static inline uint32_t bam_cigar_op_code(char c) {
    switch (c) {
        case 'M': return 0;
        case 'I': return 1;
        case 'D': return 2;
        case 'N': return 3;
        case 'S': return 4;
        case 'H': return 5;
        case 'P': return 6;
        case '=': return 7;
        case 'X': return 8;
        default: return 0;
    }
}

static inline uint16_t bam_reg2bin(int32_t beg, int32_t end) {
    --end;
    if (beg >> 14 == end >> 14) return static_cast<uint16_t>(((1 << 15) - 1) / 7 + (beg >> 14));
    if (beg >> 17 == end >> 17) return static_cast<uint16_t>(((1 << 12) - 1) / 7 + (beg >> 17));
    if (beg >> 20 == end >> 20) return static_cast<uint16_t>(((1 << 9) - 1) / 7 + (beg >> 20));
    if (beg >> 23 == end >> 23) return static_cast<uint16_t>(((1 << 6) - 1) / 7 + (beg >> 23));
    if (beg >> 26 == end >> 26) return static_cast<uint16_t>(((1 << 3) - 1) / 7 + (beg >> 26));
    return 0;
}

static inline std::string sam_format_cigar(const std::vector<std::pair<int, char>>& cigar) {
    if (cigar.empty()) return "*";
    std::string out;
    out.reserve(cigar.size() * 4U);
    for (const auto& op : cigar) { out += std::to_string(op.first); out.push_back(op.second); }
    return out;
}

static inline std::string build_sam_header(const VernierIndex& idx, const std::string& ver) {
    std::string hdr = "@HD\tVN:1.6\tSO:unsorted\n";
    for (const auto& c : idx.genome.chroms) {
        hdr += "@SQ\tSN:" + c.name + "\tLN:" + std::to_string(c.length) + "\n";
    }
    hdr += "@PG\tID:vernier\tPN:vernier\tVN:" + ver + "\n";
    return hdr;
}

static inline SamStageRec make_sam_stage_rec(
    const char* qname_ptr, size_t qname_len,
    const AlignmentResult& r,
    const std::string& seq_orig,
    const char* qual_orig, size_t qual_len,
    const char* raw_cb_ptr, size_t raw_cb_len,
    const char* raw_umi_ptr, size_t raw_umi_len,
    const VernierIndex& idx
) {
    SamStageRec rec;
    rec.qname.assign(qname_ptr, qname_len);
    rec.flag = r.is_rc ? 16U : 0U;
    rec.chrom_idx = r.chrom_idx;
    rec.pos0 = static_cast<uint32_t>(r.ref_start);
    double diff_mm = (r.second_score > -1e8) ? std::max(0.0, r.score - r.second_score) : 60.0;
    double p_mm = 1.0 / (1.0 + std::exp(0.693147 * diff_mm));
    rec.mapq = static_cast<uint8_t>(std::clamp(int(-10.0 * std::log10(std::max(1e-6, std::max(r.pep, p_mm)))), 0, 60));
    rec.nh = (r.second_score > -1e8 && (r.score - r.second_score) <= 1e-6) ? 2U : 1U;
    rec.cigar = r.cigar;
    rec.seq = r.is_rc ? revcomp(seq_orig) : seq_orig;
    if (qual_orig && qual_len == seq_orig.size()) {
        rec.qual.assign(qual_orig, qual_len);
        if (r.is_rc) std::reverse(rec.qual.begin(), rec.qual.end());
    } else {
        rec.qual.clear();
    }
    if (raw_cb_ptr && raw_cb_len > 0) rec.raw_cb.assign(raw_cb_ptr, raw_cb_len);
    if (raw_umi_ptr && raw_umi_len > 0) rec.raw_umi.assign(raw_umi_ptr, raw_umi_len);
    rec.genes = r.gene_hits;
    if (r.gene_hits.empty()) {
        rec.re_tag = 'I';
    } else if (r.splice_status == 1) {
        rec.re_tag = 'N';
    } else {
        rec.re_tag = 'E';
    }
    bool has_n = false;
    for (const auto& op : r.cigar) if (op.second == 'N') { has_n = true; break; }
    if (r.splice_strand > 0) rec.xs_tag = '+';
    else if (r.splice_strand < 0) rec.xs_tag = '-';
    else if (has_n && r.gene_hits.size() == 1 && r.gene_hits[0] < idx.gtf.genes.size()) {
        rec.xs_tag = (idx.gtf.genes[r.gene_hits[0]].strand < 0) ? '-' : '+';
    } else {
        rec.xs_tag = 0;
    }
    return rec;
}

static inline void finalize_sam_or_bam(
    SamStageFile& stage,
    const std::string& out_path,
    const VernierIndex& idx,
    const SamCorrectionMaps& maps,
    const std::string& ver = "0.0.0"
) {
    const std::string hdr = build_sam_header(idx, ver);
    const bool is_bam = sam_path_is_bam(out_path);

    auto resolve_tags = [&](const SamStageRec& r, std::string& corr_cb, std::string& corr_umi,
                            std::string& gx, std::string& gn, int32_t& xf) {
        if (!r.raw_cb.empty()) {
            auto itc = maps.cb_remap.find(r.raw_cb);
            corr_cb = (itc != maps.cb_remap.end()) ? itc->second : r.raw_cb;
            if (maps.matrix_known && !maps.valid_cbs.count(corr_cb)) corr_cb.clear();
        } else {
            corr_cb.clear();
        }
        if (!r.raw_umi.empty()) {
            corr_umi = r.raw_umi;
            const auto tail = maps.umi_tail.find(r.raw_cb);
            uint64_t upk = 0;
            if (tail != maps.umi_tail.end() && pack_dna_inline(r.raw_umi, upk)) {
                static constexpr const char* BASES = "ACGT";
                corr_umi = unpack_dna_inline(append_shifted_base(upk, uint64_t(std::strchr(BASES, tail->second) - BASES)));
            }
            const std::string seen_umi = corr_umi;
            if (!corr_cb.empty() && !r.genes.empty()) {
                for (uint32_t g : r.genes) {
                    SamUmiKey uk{corr_cb, g, seen_umi};
                    auto itu = maps.umi_remap.find(uk);
                    if (itu != maps.umi_remap.end()) { corr_umi = itu->second; break; }
                }
            }
        } else {
            corr_umi.clear();
        }
        gx.clear(); gn.clear();
        for (size_t j = 0; j < r.genes.size(); ++j) {
            uint32_t g = r.genes[j];
            if (g >= idx.gtf.genes.size()) continue;
            if (!gx.empty()) { gx.push_back(';'); gn.push_back(';'); }
            gx += idx.gtf.genes[g].gene_id;
            gn += idx.gtf.genes[g].gene_name;
        }
        // Cell Ranger / STARsolo xf:i bitmask: 1=mapped to transcriptome, 8=unique gene, 16=molecule-valid
        xf = 0;
        if (!r.genes.empty()) {
            xf |= 1;
            if (r.genes.size() == 1) xf |= 8;
            if (!corr_cb.empty() && (!maps.has_umi || !corr_umi.empty())) xf |= 16;
        }
    };

    if (!is_bam) {
        std::ofstream out(out_path, std::ios::binary | std::ios::trunc);
        if (!out) throw std::runtime_error("Cannot open SAM output path: " + out_path);
        out.write(hdr.data(), static_cast<std::streamsize>(hdr.size()));
        std::string corr_cb, corr_umi, gx, gn, line;
        line.reserve(512);
        stage.stream_read([&](const SamStageRec& r) {
            if (r.chrom_idx >= idx.genome.chroms.size())
                throw std::runtime_error("SAM record chrom_idx out of bounds");
            int32_t xf = 0;
            resolve_tags(r, corr_cb, corr_umi, gx, gn, xf);
            line.clear();
            line += r.qname;
            line += '\t'; line += std::to_string(r.flag);
            line += '\t'; line += idx.genome.chroms[r.chrom_idx].name;
            line += '\t'; line += std::to_string(uint64_t(r.pos0) + 1ULL);
            line += '\t'; line += std::to_string(r.mapq);
            line += '\t'; line += sam_format_cigar(r.cigar);
            line += "\t*\t0\t0\t";
            line += r.seq;
            line += '\t';
            if (r.qual.size() == r.seq.size() && !r.qual.empty()) line += r.qual;
            else line.push_back('*');
            line += "\tNH:i:"; line += std::to_string(r.nh);
            line += "\tRE:A:"; line.push_back(r.re_tag);
            if (r.xs_tag) { line += "\tXS:A:"; line.push_back(r.xs_tag); }
            if (!r.raw_cb.empty()) {
                line += "\tCR:Z:"; line += r.raw_cb;
                if (!corr_cb.empty()) { line += "\tCB:Z:"; line += corr_cb; }
            }
            if (!r.raw_umi.empty()) {
                line += "\tUR:Z:"; line += r.raw_umi;
                if (!corr_umi.empty()) { line += "\tUB:Z:"; line += corr_umi; }
            }
            if (!gx.empty()) {
                line += "\tGX:Z:"; line += gx;
                line += "\tGN:Z:"; line += gn;
            }
            line += "\txf:i:"; line += std::to_string(xf);
            line.push_back('\n');
            out.write(line.data(), static_cast<std::streamsize>(line.size()));
        });
        out.flush();
        if (!out) throw std::runtime_error("Write error finalizing SAM output: " + out_path);
        return;
    }

    // Native BGZF-compressed BAMv1 writer (RFC-1952 BGZF + SAMv1.6 binary alignment blocks)
    for (const auto& c : idx.genome.chroms) {
        if (c.length > static_cast<uint64_t>(INT32_MAX)) {
            throw std::runtime_error("BAMv1 contig length exceeds 2 GiB limit: " + c.name);
        }
    }
    BgzfWriter bw(out_path);
    bw.write("BAM\x01", 4);
    bw.write_u32(static_cast<uint32_t>(hdr.size()));
    bw.write(hdr.data(), hdr.size());
    bw.write_u32(static_cast<uint32_t>(idx.genome.chroms.size()));
    for (const auto& c : idx.genome.chroms) {
        uint32_t l_name = static_cast<uint32_t>(c.name.size() + 1U);
        bw.write_u32(l_name);
        bw.write(c.name.c_str(), l_name);
        bw.write_i32(static_cast<int32_t>(c.length));
    }

    std::string corr_cb, corr_umi, gx, gn;
    std::vector<uint8_t> rec_buf;
    rec_buf.reserve(1024);
    auto push_u8 = [&](uint8_t v) { rec_buf.push_back(v); };
    auto push_u16 = [&](uint16_t v) {
        rec_buf.push_back(static_cast<uint8_t>(v & 0xFFU));
        rec_buf.push_back(static_cast<uint8_t>((v >> 8) & 0xFFU));
    };
    auto push_u32 = [&](uint32_t v) {
        rec_buf.push_back(static_cast<uint8_t>(v & 0xFFU));
        rec_buf.push_back(static_cast<uint8_t>((v >> 8) & 0xFFU));
        rec_buf.push_back(static_cast<uint8_t>((v >> 16) & 0xFFU));
        rec_buf.push_back(static_cast<uint8_t>((v >> 24) & 0xFFU));
    };
    auto push_i32 = [&](int32_t v) { push_u32(static_cast<uint32_t>(v)); };
    auto push_tag_Z = [&](char t0, char t1, const std::string& v) {
        push_u8(static_cast<uint8_t>(t0)); push_u8(static_cast<uint8_t>(t1)); push_u8('Z');
        rec_buf.insert(rec_buf.end(), v.begin(), v.end());
        push_u8(0);
    };
    auto push_tag_i = [&](char t0, char t1, int32_t v) {
        push_u8(static_cast<uint8_t>(t0)); push_u8(static_cast<uint8_t>(t1)); push_u8('i');
        push_i32(v);
    };
    auto push_tag_A = [&](char t0, char t1, char v) {
        push_u8(static_cast<uint8_t>(t0)); push_u8(static_cast<uint8_t>(t1)); push_u8('A');
        push_u8(static_cast<uint8_t>(v));
    };

    stage.stream_read([&](const SamStageRec& r) {
        if (r.chrom_idx >= idx.genome.chroms.size())
            throw std::runtime_error("BAM record chrom_idx out of bounds");
        int32_t xf = 0;
        resolve_tags(r, corr_cb, corr_umi, gx, gn, xf);
        rec_buf.clear();
        int32_t ref_len = 0;
        for (const auto& op : r.cigar) {
            if (op.second == 'M' || op.second == 'D' || op.second == 'N' || op.second == '=' || op.second == 'X') {
                ref_len += op.first;
            }
        }
        int32_t pos = static_cast<int32_t>(r.pos0);
        uint16_t bin = bam_reg2bin(pos, pos + std::max(1, ref_len));
        uint8_t l_read_name = static_cast<uint8_t>(std::min<size_t>(254U, r.qname.size()) + 1U);
        const bool long_cigar = (r.cigar.size() > 65535U);
        uint16_t n_cigar_op = long_cigar ? uint16_t(2U) : static_cast<uint16_t>(r.cigar.size());
        uint32_t l_seq = static_cast<uint32_t>(r.seq.size());

        push_i32(static_cast<int32_t>(r.chrom_idx));
        push_i32(pos);
        push_u8(l_read_name);
        push_u8(r.mapq);
        push_u16(bin);
        push_u16(n_cigar_op);
        push_u16(r.flag);
        push_u32(l_seq);
        push_i32(-1);
        push_i32(-1);
        push_i32(0);

        // read_name (NUL-terminated)
        size_t qn = size_t(l_read_name) - 1U;
        rec_buf.insert(rec_buf.end(), r.qname.begin(), r.qname.begin() + static_cast<std::ptrdiff_t>(qn));
        push_u8(0);
        // cigar (SAMv1 CG:B,I placeholder for >65,535 ops!)
        if (long_cigar) {
            push_u32((l_seq << 4) | 4U);
            push_u32((static_cast<uint32_t>(std::max(0, ref_len)) << 4) | 3U);
        } else {
            for (const auto& op : r.cigar) {
                push_u32((static_cast<uint32_t>(op.first) << 4) | bam_cigar_op_code(op.second));
            }
        }
        // 4-bit packed seq
        for (size_t i = 0; i < l_seq; i += 2) {
            uint8_t b0 = bam_base_code(r.seq[i]);
            uint8_t b1 = (i + 1 < l_seq) ? bam_base_code(r.seq[i + 1]) : 0;
            push_u8(static_cast<uint8_t>((b0 << 4) | b1));
        }
        // raw Phred-33 qual (0xFF per BAMv1 spec when QUAL is absent)
        if (r.qual.size() == l_seq) {
            for (size_t i = 0; i < l_seq; ++i) {
                int qv = static_cast<int>(static_cast<unsigned char>(r.qual[i])) - 33;
                push_u8(static_cast<uint8_t>(std::clamp(qv, 0, 93)));
            }
        } else {
            for (size_t i = 0; i < l_seq; ++i) push_u8(0xFFU);
        }
        // aux tags
        if (long_cigar) {
            push_u8('C'); push_u8('G'); push_u8('B'); push_u8('I');
            push_u32(static_cast<uint32_t>(r.cigar.size()));
            for (const auto& op : r.cigar) {
                push_u32((static_cast<uint32_t>(op.first) << 4) | bam_cigar_op_code(op.second));
            }
        }
        push_tag_i('N', 'H', static_cast<int32_t>(r.nh));
        push_tag_A('R', 'E', r.re_tag);
        if (r.xs_tag) push_tag_A('X', 'S', r.xs_tag);
        if (!r.raw_cb.empty()) {
            push_tag_Z('C', 'R', r.raw_cb);
            if (!corr_cb.empty()) push_tag_Z('C', 'B', corr_cb);
        }
        if (!r.raw_umi.empty()) {
            push_tag_Z('U', 'R', r.raw_umi);
            if (!corr_umi.empty()) push_tag_Z('U', 'B', corr_umi);
        }
        if (!gx.empty()) {
            push_tag_Z('G', 'X', gx);
            push_tag_Z('G', 'N', gn);
        }
        push_tag_i('x', 'f', xf);

        bw.write_u32(static_cast<uint32_t>(rec_buf.size()));
        bw.write(rec_buf.data(), rec_buf.size());
    });
    bw.close();
}

} // namespace vernier
