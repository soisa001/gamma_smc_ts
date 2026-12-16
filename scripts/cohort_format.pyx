"""HTSlib FORMAT block access and on-the-fly CSI creation for the cohort merge."""
from libc.stdlib cimport free
from libc.stdint cimport uint32_t, uint64_t
from cpython.bytes cimport PyBytes_FromStringAndSize
from pysam.libcbcf cimport VariantFile, VariantRecord, VariantHeader, BaseIterator
from pysam.libchtslib cimport (
    BCF_HT_INT, BCF_HT_REAL, BCF_HT_STR, bcf_get_format_values, bcf_update_format,
    bcf_hdr_write, bcf_idx_init, bcf_idx_save, bcf_float_missing, bcf_float_vector_end,
    bcf_int32_missing, bcf_int32_vector_end, bcf_get_info, bcf_index_load2,
    hts_idx_t, hts_idx_get_stat, hts_idx_destroy,
    bcf_hdr_add_sample, bcf_hdr_sync,
    bgzf_tell, bgzf_read, hts_idx_init, hts_idx_push, hts_idx_finish,
    hts_idx_save_as, HTS_FMT_CSI,
)
import numpy as np


def indexed_spans(BaseIterator query):
    """Copy HTSlib's virtual chunks before the iterator seeks into the data file."""
    if query.iter == NULL:
        raise ValueError("Could not query input index")
    return [(query.iter.off[i].u, query.iter.off[i].v) for i in range(query.iter.n_off)]


def stream_offset(VariantFile reader):
    # pysam disables tell() on pipes, but BGZF tracks the compressed offset
    # internally even on a non-seekable file descriptor.
    return bgzf_tell(reader.htsfile.fp.bgzf)


def skip_prefix(VariantFile reader, int length):
    cdef char buffer[65536]
    if length < 0 or length > 65535 or bgzf_read(reader.htsfile.fp.bgzf, buffer, length) != length:
        raise OSError("Could not restore the BGZF in-block cursor")


def write_part_header(VariantFile output, bint first):
    if first and bcf_hdr_write(output.htsfile, output.header.ptr) < 0:
        raise OSError("Could not write BCF header")
    output.header_written = True


def joined_index(bytes filename, int tid, uint64_t first_offset, parts):
    """Rebase virtual offsets from each compressed fragment onto the composed BCF."""
    cdef hts_idx_t *idx = hts_idx_init(tid + 1, HTS_FMT_CSI, first_offset, 14, 5)
    cdef uint64_t base = 0, offset = first_offset
    cdef const uint64_t[:, :] rows
    cdef Py_ssize_t i
    if idx == NULL:
        raise MemoryError("CSI allocation failed")
    try:
        for size, table in parts:
            rows = table
            if rows.shape[1] != 3:
                raise ValueError("Invalid BCF offset table")
            for i in range(rows.shape[0]):
                if base + rows[i, 2] <= offset or rows[i, 2] > (<uint64_t>size << 16):
                    raise ValueError("Invalid BCF record offsets")
                offset = base + rows[i, 2]
                if hts_idx_push(idx, tid, rows[i, 0], rows[i, 1], offset, 1) < 0:
                    raise ValueError("Unsorted BCF or unsupported coordinate")
            base += <uint64_t>size << 16
        if hts_idx_finish(idx, offset) < 0 or hts_idx_save_as(idx, b"merged.bcf", filename, HTS_FMT_CSI) < 0:
            raise OSError("Could not save composed CSI")
    finally:
        hts_idx_destroy(idx)


def explicit_end(VariantRecord record):
    return bcf_get_info(record.header.ptr, record.ptr, b"END") != NULL


def append_samples(VariantHeader header, names):
    # Sync once per batch. Syncing after every sample is quadratic at 100k.
    for name in names:
        if bcf_hdr_add_sample(header.ptr, name.encode()) < 0:
            raise ValueError("Could not append sample to merged header")
    if bcf_hdr_sync(header.ptr) < 0:
        raise ValueError("Could not finalize sample header")


def start_index(VariantFile output, bytes filename):
    if bcf_hdr_write(output.htsfile, output.header.ptr) < 0:
        raise OSError("Could not write BCF header")
    output.header_written = True
    if bcf_idx_init(output.htsfile, output.header.ptr, 14, filename) < 0:
        raise OSError("Could not start CSI")


def finish_index(VariantFile output):
    if bcf_idx_save(output.htsfile) < 0:
        raise OSError("Could not finish CSI")


def index_count(bytes filename, int contig_id):
    cdef hts_idx_t *idx = bcf_index_load2(b"stream.bcf", filename)
    cdef uint64_t mapped = 0, unmapped = 0
    if idx == NULL:
        raise OSError("Could not reopen completed CSI")
    try:
        if hts_idx_get_stat(idx, contig_id, &mapped, &unmapped) < 0 or unmapped:
            raise ValueError("Invalid CSI record statistics")
        return mapped
    finally:
        hts_idx_destroy(idx)


cdef bytes extract(VariantRecord record, bytes tag, int kind):
    cdef void *buffer = NULL
    cdef int capacity = 0, count
    try:
        count = bcf_get_format_values(record.header.ptr, record.ptr, tag, &buffer, &capacity, kind)
        if count <= 0:
            raise ValueError(f"Invalid FORMAT/{tag.decode()}")
        return PyBytes_FromStringAndSize(<char*>buffer, count if kind == BCF_HT_STR else 4 * <Py_ssize_t>count)
    finally:
        free(buffer)


def attach(VariantRecord site, VariantHeader header, records, sizes, int total):
    # header was copied from the sites header; existing dictionary IDs stay identical.
    site.header = header
    site.ptr.n_sample = total
    cdef bytes tag, packed
    cdef int kind, elements
    fields = dict.fromkeys(key for rec in records if rec is not None for key in rec.format)
    for key in sorted(fields, key=lambda k: k != "GT"):
        typ = header.formats[key].type
        if key == "GT" or typ == "Integer":
            kind, dtype = BCF_HT_INT, np.uint32
            missing = 0 if key == "GT" else <uint32_t>bcf_int32_missing
            end = <uint32_t>bcf_int32_vector_end
        elif typ == "Float":
            kind, dtype = BCF_HT_REAL, np.uint32  # copy the IEEE bits, including HTSlib sentinels
            missing, end = bcf_float_missing, bcf_float_vector_end
        elif typ in ("String", "Character"):
            kind, dtype, missing, end = BCF_HT_STR, np.uint8, ord("."), 0
        else:
            raise ValueError(f"Unsupported FORMAT/{key} type {typ}")
        tag = key.encode()
        blocks = []
        for rec, size in zip(records, sizes):
            if rec is None or key not in rec.format:
                blocks.append(None)
            else:
                blocks.append(np.frombuffer(extract(rec, tag, kind), dtype=dtype).reshape(size, -1))
        width = max(block.shape[1] for block in blocks if block is not None)
        if key == "GT" and any(block is None for block in blocks):
            width = max(2, width)  # absent calls on these diploid autosomes are ./.
        if total * width > 2147483647:
            raise ValueError(f"FORMAT/{key} exceeds HTSlib record size")
        pieces = []
        for block, size in zip(blocks, sizes):
            if block is None or block.shape[1] < width:
                padded = np.full((size, width), end, dtype=dtype)
                if block is None:
                    padded[:, :(2 if key == "GT" else 1)] = missing
                else:
                    padded[:, :block.shape[1]] = block
                block = padded
            pieces.append(memoryview(block).cast("B"))
        packed = b"".join(pieces)
        elements = total * width
        if bcf_update_format(header.ptr, site.ptr, tag, <const char*>packed, elements, kind) < 0:
            raise ValueError(f"Could not set FORMAT/{key}")
    return site
