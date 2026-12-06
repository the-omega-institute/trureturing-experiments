"""Replay the increasing-order single-thread catalogue screen with one 600s deadline."""

import hashlib
import json
import os
from pathlib import Path
import resource
import struct
import subprocess
import time
import zipfile

ARCHIVE = Path("catalogue.zip")
ARCHIVE_SHA256 = "abd8e9c9739b7d2a2fbfef3facbdae7c9acf38698f5d00005c0be9b345ac8189"
COUNTS = {9: (778, 11079), 10: (4239, 102771), 11: (28940, 1275419),
          12: (264164, 21101335), 13: (3163262, 3163262)}
LIMIT = 600


def zip_member(zip_file, order):
    member = zip_file.getinfo(f"quandles_of_order_{order}.txt")
    if member.compress_type != zipfile.ZIP_DEFLATED or member.flag_bits & 1:
        raise ValueError("unexpected ZIP encoding")
    with ARCHIVE.open("rb") as file:
        file.seek(member.header_offset)
        header = file.read(30)
        if header[:4] != b"PK\x03\x04":
            raise ValueError("missing local ZIP header")
        name_length, extra_length = struct.unpack_from("<HH", header, 26)
        if file.read(name_length) != member.filename.encode():
            raise ValueError("ZIP local filename mismatch")
    offset = member.header_offset + 30 + name_length + extra_length
    return offset, member.compress_size, member.file_size, member.CRC


def run():
    with ARCHIVE.open("rb") as file:
        if hashlib.file_digest(file, "sha256").hexdigest() != ARCHIVE_SHA256:
            raise ValueError("unexpected published archive")
    with open("affine-controls.bin", "rb") as file:
        subprocess.run(["./screen", "control"], stdin=file, check=True)
    start = time.monotonic()
    with zipfile.ZipFile(ARCHIVE) as catalogue:
        for order, (nonreductive, total) in COUNTS.items():
            offset, packed, size, crc = zip_member(catalogue, order)
            command = ["./screen", str(order), str(nonreductive), str(total),
                       str(ARCHIVE), str(offset), str(packed), str(size), str(crc)]
            before = time.monotonic()
            prior = resource.getrusage(resource.RUSAGE_CHILDREN)
            tmp = Path(f"order-{order}.partial")
            print(f"start {order} {packed=} {size=} crc={crc:08x}", flush=True)
            with tmp.open("w") as output:
                child = subprocess.run(command, stdout=output, check=False,
                                       timeout=max(0, LIMIT - (before - start)))
            if child.returncode:
                raise SystemExit(f"order {order} exited {child.returncode}")
            if time.monotonic() - start > LIMIT:
                raise SystemExit(f"order {order} crossed the {LIMIT}s cap")
            tmp.replace(f"order-{order}.txt")
            current = resource.getrusage(resource.RUSAGE_CHILDREN)
            with open(f"order-{order}.txt") as output:
                print(output.readline().strip(), flush=True)
            print(json.dumps({
                "order": order, "status": child.returncode, "wall_s": time.monotonic() - before,
                "elapsed_s": time.monotonic() - start, "deflate_bytes": packed,
                "uncompressed_bytes": size, "crc32": f"{crc:08x}",
                "user_s": current.ru_utime - prior.ru_utime,
                "system_s": current.ru_stime - prior.ru_stime,
                "child_maxrss_platform_units": current.ru_maxrss,
                "disk_available_bytes": os.statvfs(".").f_bavail * os.statvfs(".").f_frsize,
            }), flush=True)


if __name__ == "__main__":
    run()
