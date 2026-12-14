"""Download pinned third-party binaries into ./tools and record provenance.

Writes tools/tools_manifest.json with URL, download date, SHA-256 and the
version string each tool reports. Re-running skips tools already present.
"""
import datetime as dt
import hashlib
import json
import subprocess
import tarfile
import zipfile
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[1]
TOOLS = ROOT / "tools"
MANIFEST = TOOLS / "tools_manifest.json"

SOURCES = {
    "muscle": {
        "url": "https://github.com/rcedgar/muscle/releases/download/v5.3/muscle-win64.v5.3.exe",
        "dest": "muscle.exe",
        "version_cmd": ["-version"],
        "citation": "Edgar RC (2022) Muscle5: High-accuracy alignment ensembles enable unbiased assessments of sequence homology and phylogeny. Nat Commun 13:6968.",
    },
    "fasttree": {
        "url": "https://morgannprice.github.io/fasttree/FastTree.exe",
        "dest": "FastTree.exe",
        "version_cmd": ["-expert"],
        "citation": "Price MN, Dehal PS, Arkin AP (2010) FastTree 2 - approximately maximum-likelihood trees for large alignments. PLoS ONE 5:e9490.",
    },
    "blast+": {
        "url": "https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/2.17.0/ncbi-blast-2.17.0+-x64-win64.tar.gz",
        "dest": "ncbi-blast-2.17.0+",
        "archive": True,
        "exe": "ncbi-blast-2.17.0+/bin/psiblast.exe",
        "version_cmd": ["-version"],
        "citation": "Camacho C et al. (2009) BLAST+: architecture and applications. BMC Bioinformatics 10:421; Altschul SF et al. (1997) Nucleic Acids Res 25:3389-3402 (PSI-BLAST).",
    },
    # Step 07 redundancy reduction. Pinned release 18-8cc5c (2025-07-27), official
    # Windows build (Cygwin-based; the zip ships mmseqs.bat + bin/ with mmseqs.exe and its DLLs).
    # Extracted into tools/mmseqs-18-8cc5c/ so the version is visible in the path.
    # bin/mmseqs.exe is called directly: mmseqs.bat always exits 0, which would hide failures.
    # The first run of mmseqs.bat installs BusyBox helpers (bash etc.) into bin/, which the
    # MMseqs2 workflows need; main() does this once after extraction.
    "mmseqs": {
        "url": "https://github.com/soedinglab/MMseqs2/releases/download/18-8cc5c/mmseqs-win64.zip",
        "dest": "mmseqs-18-8cc5c",
        "archive": True,
        "extract_to": "mmseqs-18-8cc5c",
        "exe": "mmseqs-18-8cc5c/mmseqs/bin/mmseqs.exe",
        "post_install": ["mmseqs-18-8cc5c/mmseqs/bin/busybox.exe", "--install", "-s", "mmseqs-18-8cc5c/mmseqs/bin"],
        "release": "18-8cc5c",
        "version_cmd": ["version"],
        "citation": "Steinegger M, Soding J (2017) MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets. Nat Biotechnol 35:1026-1028.",
    },
}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def download(url, dest):
    with requests.get(url, stream=True, timeout=120) as r:
        r.raise_for_status()
        with open(dest, "wb") as fh:
            for chunk in r.iter_content(1 << 20):
                fh.write(chunk)


def tool_version(exe, args):
    out = subprocess.run([str(exe), *args], capture_output=True, text=True)
    text = (out.stdout + out.stderr).strip().splitlines()
    return text[0] if text else ""


def main():
    TOOLS.mkdir(exist_ok=True)
    manifest = json.loads(MANIFEST.read_text()) if MANIFEST.exists() else {}
    for name, src in SOURCES.items():
        if name in manifest and (TOOLS / src.get("exe", src["dest"])).exists():
            print(f"{name}: present ({manifest[name]['version']})")
            continue
        fname = src["url"].rsplit("/", 1)[-1]
        target = TOOLS / (fname if src.get("archive") else src["dest"])
        print(f"{name}: downloading {src['url']}")
        download(src["url"], target)
        digest = sha256(target)
        if src.get("archive"):
            dest_dir = TOOLS / src.get("extract_to", "")
            if zipfile.is_zipfile(target):
                with zipfile.ZipFile(target) as zf:
                    for member in zf.namelist():  # refuse absolute / parent-relative members
                        if member.startswith(("/", "\\")) or ".." in Path(member).parts:
                            raise RuntimeError(f"unsafe path in archive: {member}")
                    zf.extractall(dest_dir)
            else:
                with tarfile.open(target) as tf:
                    tf.extractall(dest_dir)
            target.unlink()
        if src.get("post_install"):
            cmd = [str(TOOLS / src["post_install"][0]), *[a if a.startswith("-") else str(TOOLS / a)
                                                          for a in src["post_install"][1:]]]
            subprocess.run(cmd, capture_output=True)
        exe = TOOLS / src.get("exe", src["dest"])
        manifest[name] = {
            "url": src["url"],
            "downloaded": dt.datetime.now().isoformat(timespec="seconds"),
            "sha256_of_download": digest,
            "path": str(exe.relative_to(ROOT)),
            "version": (f"{src['release']} (commit {tool_version(exe, src['version_cmd'])})"
                        if src.get("release") else tool_version(exe, src["version_cmd"])),
            "citation": src["citation"],
        }
        print(f"{name}: {manifest[name]['version']}")
        MANIFEST.write_text(json.dumps(manifest, indent=2))
    MANIFEST.write_text(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
