#!/usr/bin/env python3
"""
Encode any file to a printable Base32 text file with per-line CRC checksums.
Usage:  python encode.py <input_file> [output.txt]
"""
import sys, os, base64
from reedsolo import RSCodec

DATA_BYTES = 64    # raw bytes per line -> ~103 base32 chars
PARITY     = 16    # RS parity bytes per line -> ~26 extra base32 chars (total 128)
rsc = RSCodec(PARITY)

def crc16(data: bytes) -> int:
    # CRC-16/CCITT-FALSE
    crc = 0xFFFF
    for b in data:
        crc ^= b << 8
        for _ in range(8):
            crc = ((crc << 1) ^ 0x1021) & 0xFFFF if crc & 0x8000 else (crc << 1) & 0xFFFF
    return crc

def encode(in_path: str, out_path: str):
    with open(in_path, "rb") as f:
        data = f.read()

    name = os.path.basename(in_path)
    size = len(data)

    # Chunk raw bytes, RS-encode each chunk, then Base32 the result.
    chunks = [data[i:i+DATA_BYTES] for i in range(0, len(data), DATA_BYTES)]
    lines = [base64.b32encode(bytes(rsc.encode(c))).decode("ascii") for c in chunks]

    with open(out_path, "w", newline="\n") as f:
        f.write(f"=== FILE: {name}  SIZE: {size}  LINES: {len(lines)}  RS: {DATA_BYTES}+{PARITY} ===\n")
        for chunk in lines:
            c = crc16(chunk.encode("ascii"))
            f.write(f"{chunk}  [CRC:{c:04X}]\n")
        f.write("=== END ===\n")

    print(f"Wrote {out_path}: {len(lines)} lines, {size} bytes (+{PARITY*len(lines)} parity bytes)")

if __name__ == "__main__":
    if len(sys.argv) < 2:
        print(__doc__); sys.exit(1)
    inp = sys.argv[1]
    out = sys.argv[2] if len(sys.argv) > 2 else inp + ".paper.txt"
    encode(inp, out)
