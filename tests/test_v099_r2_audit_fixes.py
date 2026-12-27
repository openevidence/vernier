import random
import subprocess
from pathlib import Path
import numpy as np
from vernier._native_bridge import read_layout_native
from vernier.chemistry import infer_chemistry_from_streams


def test_v099_double_stagger_multi_segment_refuses_silently_corrupted_layout():
    """Blocker 2: two independently staggered technical segments must NOT emit a confidence=1.0 corrupted layout."""
    rng = random.Random(9902)
    w0 = ["".join(rng.choice("ACGT") for _ in range(8)) for _ in range(48)]
    w1 = ["".join(rng.choice("ACGT") for _ in range(8)) for _ in range(48)]
    lnk0, lnk1 = "GTCGAATCGA", "CTAGCATGCT"
    cells = [(rng.choice(w0), rng.choice(w1)) for _ in range(150)]
    cdna_pool = ["".join(rng.choice("ACGT") for _ in range(90)) for _ in range(300)]

    def make_streams(stagger0: bool, stagger1: bool):
        s0, s1, s2 = [], [], []
        for _ in range(6000):
            b0, b1 = rng.choice(cells)
            u = "".join(rng.choice("ACGT") for _ in range(8))
            p0 = rng.choice(["", "A", "AC", "ACG"]) if stagger0 else ""
            p1 = rng.choice(["", "T", "TG", "TGC"]) if stagger1 else ""
            s0.append((p0 + lnk0 + b0 + "GGTTCCAA")[:32])
            s1.append((p1 + lnk1 + b1 + u + "AACC")[:36])
            s2.append(rng.choice(cdna_pool))
        return [s0, s1, s2]

    # Control: single stagger (seg0 unstaggered, seg1 staggered) MUST succeed cleanly!
    lay_single = read_layout_native(make_streams(False, True))
    assert lay_single["named"] is True and lay_single["confidence"] > 0.95 and lay_single["linked"], lay_single

    # Double stagger (both seg0 & seg1 staggered): MUST NOT silently emit a bogus high-confidence layout!
    lay_double = read_layout_native(make_streams(True, True))
    assert lay_double["named"] is False, lay_double


def test_v099_long_read_layout_normalizes_lowercase_and_rna_u():
    """Non-blocker 1: direct infer_chemistry_from_streams([reads]) must normalize lowercase and RNA U -> T."""
    rng = random.Random(9903)
    adapter = "CTACACGACGCTCTTCCGATCT"
    cbs = ["".join(rng.choice("ACGT") for _ in range(16)) for _ in range(60)]
    reads_upper = [
        adapter + rng.choice(cbs) + "".join(rng.choice("ACGT") for _ in range(12)) + "T" * 16 + "".join(rng.choice("ACGT") for _ in range(300))
        for _ in range(600)
    ]
    reads_lower = [s.lower() for s in reads_upper]
    reads_rna_u = [s.replace("T", "U") for s in reads_upper]

    sp_u = infer_chemistry_from_streams([reads_upper])
    sp_l = infer_chemistry_from_streams([reads_lower])
    sp_r = infer_chemistry_from_streams([reads_rna_u])
    assert sp_u.cb_len == 16 and sp_u.umi_len == 12
    assert sp_l.cb_len == 16 and sp_l.umi_len == 12
    assert sp_r.cb_len == 16 and sp_r.umi_len == 12


def test_v099_sra_choose_rejects_trailing_garbage_and_linked_t1_safe(tmp_path):
    """Non-blockers 2 & 3: SraLayout::choose rejects trailing garbage; LinkedLayout::fit(T=1) does not div-by-zero."""
    inc = Path(__file__).resolve().parents[1] / "src" / "vernier" / "_native"
    src = r"""
#include <cassert>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>
#include "vernier_sra.hpp"
#include "vernier_linked.hpp"

int main() {
    vernier::SraLayout sl;
    vernier::SraSegmentInfo s0{}, s1{}; s0.seg_idx = 0; s1.seg_idx = 1;
    sl.segments.push_back(s0); sl.segments.push_back(s1);
    sl.choose("0:8|1:0");
    bool threw = false;
    try { sl.choose("0:8|1:0;junk"); } catch (const std::runtime_error&) { threw = true; }
    assert(threw);
    bool threw2 = false;
    try { sl.choose("0:8|1:0 extra"); } catch (const std::runtime_error&) { threw2 = true; }
    assert(threw2);

    // T == 1 guard in LinkedLayout::fit (no log2(1) == 0 division by zero)
    vernier::LinkedLayout lk;
    vernier::LinkedLayout::Frame f;
    f.cls = {1};
    f.parts = {{0, 1}};
    f.count.resize(1);
    f.count[0][0] = 10;
    std::vector<std::string> reads(20, "A");
    (void)lk.fit(reads, f, 1);
    return 0;
}
"""
    cpp = tmp_path / "chk_nb.cpp"; exe = tmp_path / "chk_nb"
    cpp.write_text(src)
    subprocess.run(["g++", "-O2", "-g", "-std=c++20", "-ftrivial-auto-var-init=pattern", "-fsanitize=address,undefined",
                    "-Wall", "-Wextra", "-Werror", "-Wno-unknown-pragmas", f"-I{inc}", str(cpp), "-o", str(exe)], check=True)
    subprocess.run([str(exe)], check=True)


def test_td276_empty_barcode_zero_umi_clean_under_pipeline(tmp_path):
    """TD-276: zero-mapping / empty-barcode input produces clean empty AnnData with finite arrays."""
    from vernier.chemistry import ChemistrySpec
    from vernier.pipeline import Vernier

    fa, gtf = tmp_path / "g.fa", tmp_path / "g.gtf"
    fa.write_text(">chr1\n" + "ACGT" * 200 + "\n")
    gtf.write_text('chr1\tsim\texon\t1\t800\t.\t+\t.\tgene_id "G1"; gene_name "G1"; transcript_id "T1";\n')
    v = Vernier.from_reference(fa, gtf, n_threads=2)
    r1, r2 = tmp_path / "e1.fq", tmp_path / "e2.fq"
    # Reads with 100% N barcodes -> 0 valid barcodes / 0 UMIs!
    with open(r1, "w") as o1, open(r2, "w") as o2:
        for k in range(50):
            o1.write(f"@r{k}\n{'N'*26}\n+\n{'I'*26}\n")
            o2.write(f"@r{k}\n{'G'*80}\n+\n{'I'*80}\n")
    spec = ChemistrySpec(mode="standard_droplet", cb_stream=0, cdna_stream=1, cb_spans=[(0, 16)], umi_span=(16, 26))
    a = v.map_and_quantify([r1, r2], chemistry=spec, protocol_strand="forward")
    assert a.n_obs == 0 and float(a.X.sum()) == 0.0
