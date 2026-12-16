"""Stream indexed BGZF spans through gcloud without staging chromosome inputs."""
import json
import logging
from pathlib import Path
import struct
import subprocess
import sys
import time
import zlib


def byte_range(source, start, stop):
    """Yield exactly [start, stop) of a generation-pinned object, resuming short reads."""
    if not 0 <= start < stop <= source["size"]:
        raise ValueError("Invalid indexed byte range")
    uri = f"{source['uri']}#{source['generation']}"
    offset = start
    stalled = 0
    for attempt in range(65):
        before = offset
        cmd = ["gcloud", "storage", "cat", f"--range={offset}-{stop-1}", uri]
        with subprocess.Popen(cmd, stdout=subprocess.PIPE) as proc:
            try:
                with proc.stdout as pipe:
                    while data := pipe.read(1 << 20):
                        offset += len(data)
                        if offset > stop:
                            raise ValueError(f"Excess bytes from {uri}")
                        yield data
            except BaseException:
                proc.kill()
                raise
            status = proc.wait()
        if offset == stop:
            if status:
                raise subprocess.CalledProcessError(status, cmd)
            return
        if offset - before >= 1 << 20:
            stalled = 0
        if stalled >= 6 or attempt == 64:
            raise OSError(f"Range retries exhausted for {uri} at byte {offset}")
        delay = min(60, 2 << stalled)
        logging.warning("Short range %s, resuming at byte %d of %d in %ds", uri, offset, stop, delay)
        time.sleep(delay)
        stalled += 1


def coalesce(spans):
    """Read through short gaps instead of starting another gcloud process."""
    result = []
    for lo, hi in spans:
        if hi <= lo or (result and lo < result[-1][0]):
            raise ValueError("Malformed genomic index spans")
        if result and (lo >> 16) - (result[-1][1] >> 16) <= 2**21:
            result[-1] = result[-1][0], max(hi, result[-1][1])
        else:
            result.append((lo, hi))
    return result


def boundary_block(data, start, stop, dest):
    """Only a virtual offset inside a block requires inflating and reblocking it."""
    length = struct.unpack_from("<H", data, 16)[0] + 1
    if len(data) < length or data[12:16] != b"BC\x02\x00":
        raise ValueError("Invalid indexed BGZF block")
    raw = zlib.decompress(data[:length], 31)
    if start > len(raw) or (stop is not None and stop > len(raw)):
        raise ValueError("Virtual offset outside BGZF block")
    selected = raw[start:stop]
    for pos in range(0, len(selected), 64000):
        piece = selected[pos:pos+64000]
        payload = zlib.compress(piece, level=1, wbits=-15)
        dest.write(bytes.fromhex("1f8b08040000000000ff060042430200"))
        dest.write(struct.pack("<H", len(payload)+25))
        dest.write(payload)
        dest.write(struct.pack("<II", zlib.crc32(piece), len(piece)))
    return length


def copy_span(source, lo, hi, dest):
    first, left = divmod(lo, 65536)
    last, right = divmod(hi, 65536)
    end = min(last + (65536 if right else 0), source["size"])
    if first == last:
        block = b"".join(byte_range(source, first, end))
        boundary_block(block, left, right, dest)
        return
    block_start = first
    prefix = bytearray()
    suffix = bytearray()
    for data in byte_range(source, first, end):
        if block_start == first and left:
            prefix.extend(data)
            if len(prefix) < min(65536, end-first):
                continue
            used = boundary_block(prefix, left, None, dest)
            data = prefix[used:]
            prefix.clear()
            block_start += used
        take = min(len(data), last - block_start)
        if take < 0:
            raise ValueError("Invalid BGZF block order")
        dest.write(data[:take])
        block_start += take
        suffix.extend(data[take:])
    if right:
        boundary_block(suffix, 0, right, dest)


def feed(plan, number, batch, dest):
    src = plan["sources"][batch]
    header = Path(src["header"]).read_bytes()
    if len(header) <= 28:
        raise ValueError("Missing BGZF header")
    dest.write(header[:-28])
    for lo, hi in src["spans"][number]:
        copy_span(src, lo, hi, dest)
    dest.write(header[-28:])


if __name__ == "__main__":
    feed(json.loads(Path(sys.argv[1]).read_text()), int(sys.argv[2]), int(sys.argv[3]), sys.stdout.buffer)
