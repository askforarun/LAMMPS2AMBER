"""Verify the exact network snapshot in the public Zenodo ZIP using byte ranges.

Downloads the central directory and one compressed member, not the full archive.
Requires HTTP Range support and checks both CRC32 and the measured source SHA256.
"""
from pathlib import Path
from hashlib import sha256
import argparse
import gzip
import io
import json
import struct
import urllib.request
import zlib

DATA = Path(__file__).resolve().parents[1] / "data"
MEMBER_SUFFIX = "workspace/90a60f1bf1d090ebe85d2fc4030c00c7/data.anisocompression_lammps"


def request_json(url):
    with urllib.request.urlopen(url, timeout=45) as response:
        return json.load(response)


def get_range(url, start, length):
    request = urllib.request.Request(url, headers={"Range": f"bytes={start}-{start + length - 1}"})
    with urllib.request.urlopen(request, timeout=60) as response:
        if response.status != 206:
            raise ValueError("Archive server does not honor byte ranges; refusing a full archive download")
        data = response.read(length + 1)
    if len(data) != length:
        raise ValueError("Unexpected byte-range length")
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", type=int, default=24640469)
    parser.add_argument("--out", type=Path, default=DATA / "network_archive.json")
    parser.add_argument("--list-out", type=Path, help="Optional ZIP member listing for provenance diagnostics")
    args = parser.parse_args()
    record = request_json(f"https://zenodo.org/api/records/{args.record}")
    archive = next(f for f in record["files"] if f["key"] == "hydrogel_simulation_zenodo_v2.zip")
    url, size = archive["links"]["self"], archive["size"]
    tail = get_range(url, max(0, size - 65557), min(size, 65557))
    pos = tail.rfind(b"PK\x05\x06")
    if pos < 0:
        raise ValueError("ZIP end-of-directory record missing")
    _, _, _, _, entries, directory_size, directory_offset, _ = struct.unpack_from("<4s4H2IH", tail, pos)
    if directory_size > 10 * 1024**2:
        raise ValueError("Central directory exceeds the verification download bound")
    directory = get_range(url, directory_offset, directory_size)
    index, matches, names = 0, [], []
    for _ in range(entries):
        fields = struct.unpack_from("<4s6H3I5H2I", directory, index)
        if fields[0] != b"PK\x01\x02":
            raise ValueError("Malformed central directory")
        flags, method, crc, compressed, unpacked = fields[3], fields[4], fields[7], fields[8], fields[9]
        nlen, extra, comment, offset = fields[10], fields[11], fields[12], fields[16]
        name = directory[index + 46:index + 46 + nlen].decode("utf-8" if flags & 0x800 else "cp437")
        names.append(name)
        if name.endswith(MEMBER_SUFFIX) or name.endswith(MEMBER_SUFFIX + ".gz"):
            matches.append((name, method, crc, compressed, unpacked, offset))
        index += 46 + nlen + extra + comment
    if args.list_out is not None:
        args.list_out.write_text("\n".join(names) + "\n")
    if len(matches) != 1:
        raise ValueError(f"Expected one matching snapshot, found {len(matches)}")
    name, method, crc, compressed, unpacked, offset = matches[0]
    if compressed > 64 * 1024**2 or unpacked > 200 * 1024**2:
        raise ValueError("Snapshot exceeds the selective download/decompression bounds")
    header = get_range(url, offset, 30)
    if header[:4] != b"PK\x03\x04":
        raise ValueError("Local ZIP member header missing")
    nlen, extra = struct.unpack_from("<2H", header, 26)
    payload = get_range(url, offset + 30 + nlen + extra, compressed)
    if method == 8:
        content = zlib.decompress(payload, -15)
    elif method == 0:
        content = payload
    else:
        raise ValueError(f"Unsupported ZIP compression method {method}")
    if len(content) != unpacked or zlib.crc32(content) != crc:
        raise ValueError("Snapshot ZIP size/CRC mismatch")
    if name.endswith(".gz"):
        with gzip.GzipFile(fileobj=io.BytesIO(content)) as packed:
            content = packed.read(200 * 1024**2 + 1)
        if len(content) > 200 * 1024**2:
            raise ValueError("Gzip snapshot exceeds the decompression bound")
    expected = json.loads((DATA / "network_energy.json").read_text())["snapshot_sha256"]
    actual = sha256(content).hexdigest()
    if actual != expected:
        raise ValueError(f"Archived snapshot differs from measured input: {actual} != {expected}")
    result = {"record_id": record["id"], "version_doi": record["doi"],
              "concept_doi": record["conceptdoi"], "access_right": record["metadata"]["access_right"],
              "archive": archive["key"], "archive_checksum": archive["checksum"],
              "archive_bytes": size, "snapshot_member": name, "snapshot_sha256": actual,
              "measured_snapshot_sha256": expected, "snapshot_identity_confirmed": True,
              "bytes_downloaded": len(tail) + len(directory) + len(header) + len(payload)}
    args.out.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
