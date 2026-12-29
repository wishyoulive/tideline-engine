# Lossless checkpoint blocks

[The C++20 codec](../src/sim/state_block.h) works on bytes. It preserves
signed zero, NaN payloads, subnormals and the caller's exact byte order.
The surrounding archive still defines the scalar layout and validates
the physical state.

```cpp
auto frame = tl::packState(bytes);
std::vector<std::uint8_t> restored;
bool ok = tl::unpackState(frame, restored, expectedBytes);
```

Choose the output limit from known grid dimensions or the archive's
schema. For a fixed-size grid, also check `restored.size() == expectedBytes`
after success. On any error the destination keeps its previous contents.
The encoded span can point into that same destination. A successful decode
uses a temporary output vector and swaps only after all blocks pass.

## Frame layout

A frame starts with three ASCII bytes `TSB`, a version byte `1` and an
unsigned 64-bit decoded byte count. Independent blocks follow. All full
blocks decode to 65,536 bytes. The decoded count determines the length of
the last block. A little-endian Adler-32 of every preceding frame byte
closes the file. This check detects accidental corruption. It provides
no authentication.

| Tag | Contents after the tag |
| --- | --- |
| 0 | Original bytes |
| 1 | Zero fill, at least 16 bytes |
| 2 | A 16-byte pattern repeated up to the decoded extent |
| 3 | Compressed bytes in original order |
| 4 | Compressed byte differences for 4-byte records |
| 5 | Compressed byte differences for 16-byte records |

All multibyte integers in the framing use little-endian order. Tags 3
to 5 carry a two-byte compressed payload length before their tokens.
The encoder falls back to raw storage unless the result including that
length field saves space. The maximum encoded size for `n` bytes is
`n + ceil(n / 65536) + 16`. Empty input has a 16-byte frame.

A token's upper nibble gives the number of literal bytes, followed by
those bytes. A two-byte backward distance follows the literals unless
the block ends there. The lower nibble encodes the match length minus
four. A nibble of 15 adds an unsigned base-128 extension, least significant
group first. The literal extension precedes the literal data. The match
extension follows the distance. A final literal-only token must have a
zero lower nibble. Each distance points into already decoded data from
this block. Copies can overlap to encode short periodic sequences.

For filtered blocks, each byte is differenced modulo 256 against the
corresponding byte of the previous record. The first record uses zero
as its predecessor. Consecutive byte positions are stored as separate
planes. An incomplete record stays unchanged at the end. The scalar
implementation and the optional SSE2 transpose use the same format.

Before allocating the output the decoder checks the size limit, checksum,
block count, tags, payload extents and end of frame. Token decoding rejects
overlong length encodings, incomplete literals, bad distances and output
overruns. One incomplete block rejects the entire frame.

## Testing and measurement

```sh
c++ -O2 -std=c++20 -Isrc tests/state_block.cpp -o /tmp/tideline-state-block
/tmp/tideline-state-block
```

Additional file paths on the command line benchmark local data. Each
measurement is a median of eleven in-memory pack and unpack calls.
Every decoded byte is compared with the input. File I/O and simulation
time are excluded.

These samples were measured with GCC on a Linux i7-7700 while other
compiles were active. The 1024 × 640 grids came from the CPU shallow-water
solver on a sloping test beach after 20 steps of 0.016 s. Each cell held
four 32-bit floats. The plant archive already elides repeated fields. The
thermal and shelter inputs came from earlier local checkpoint recordings.

| Sample | Input bytes | Encoded bytes | Pack ms | Unpack ms |
| --- | ---: | ---: | ---: | ---: |
| Plant archive | 7,203,744 | 6,299,955 | 19.10 | 7.46 |
| Depth, momentum and foam | 10,485,760 | 2,855,670 | 8.89 | 6.04 |
| Elevation, wetness, bubble count and age | 10,485,760 | 1,889,848 | 9.52 | 6.83 |
| Foam population | 10,485,760 | 424,998 | 4.24 | 2.21 |
| Thermal checkpoint | 492,662 | 60,555 | 0.54 | 0.30 |
| Shelter checkpoint | 295,223 | 40,736 | 0.32 | 0.20 |
| All zero | 10,485,760 | 176 | 2.51 | 0.88 |
| Pseudorandom | 10,485,760 | 10,485,936 | 6.78 | 6.32 |

The compression ratio depends on spatial coherence and how much of the
shore is dry. Runtime checkpoints also pay the cost of gathering live
state, including GPU readback where applicable.
