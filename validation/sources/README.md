# Primary sources

Every number in `validation/data/` was read out of one of these
documents, and every transcribed quantity carries the page it came from.

**The PDFs are not committed.** Together they are 151 MB, one of them
alone is 123 MB, and they are unmodified US Government works that anyone
can fetch from NTRS. What IS committed is their SHA-256, inside each
case file's `source.pdf_sha256` field — so the transcription can be
audited against the exact bytes it was made from, and a substituted or
re-scanned copy is detectable.

To restore them, download each into this directory under the filename in
the first column and check the hash:

```bash
python - <<'EOF'
import hashlib, pathlib
for line in open("validation/sources/SHA256SUMS"):
    h, name = line.split()
    p = pathlib.Path("validation/sources") / name
    got = hashlib.sha256(p.read_bytes()).hexdigest() if p.exists() else "missing"
    print(f"{'ok ' if got == h else 'BAD'} {name}")
EOF
```

The dataset itself does not need them: `python validation/build_dataset.py`
verifies the transcribed cases against their own manifest, and the
acceptance campaign runs without a single PDF present.

| File | Report | NTRS | SHA-256 |
|---|---|---|---|
| `cr1150.pdf` | NASA CR-1150 | 19680023590 | `6bf6abdba4fadec2…` |
| `cr120816.pdf` | NASA CR-120816 + TM X-52844 | 19720010402 (CR-120816) | `9b157eb31a304a84…` |
| `cr135158.pdf` | NASA CR-135158 | 19770014607 | `d9155d52f777661f…` |
| `memo43059e.pdf` | NASA MEMO 4-30-59E | 19980228288 | `66ab19a16cebc1e1…` |
| `nistir3941.pdf` | NISTIR 3941 | 19910008007 | `fa870200a9e7d6d0…` |
| `nistir3959.pdf` | NISTIR 3959 | 19910018192 | `8c85ce719ef19106…` |
| `nistir3965.pdf` | NISTIR 3965 | 19910020213 | `58beebf498916356…` |
| `tmx52844.pdf` | NASA CR-120816 + TM X-52844 | 19720010402 (CR-120816) | `4253dc323f064e62…` |

All of the above are US Government works in the public domain: NASA
Contractor Reports and Technical Memoranda, a NASA Research Memorandum,
and NIST Interagency Reports.
