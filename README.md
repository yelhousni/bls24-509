# bls24-509

A Go implementation of the **BLS24-509** pairing-friendly curve, the 192-bit security
recommendation of Aranha–Fotiadis–Guillevic ([ePrint 2024/1223](https://eprint.iacr.org/2024/1223),
IACR CiC 2024), built with the [gnark-crypto](https://github.com/Consensys/gnark-crypto) code
generator.

> **Unaudited research code.** No constant-time or side-channel guarantees (same disclaimer as
> gnark-crypto).

## Parameters

| | |
|---|---|
| seed | `x₀ = 2⁵¹+2⁴⁴+2⁴¹−2³⁷+1` (the SNARK-friendly seed of 2024/1223) |
| `r = x₀⁸−x₀⁴+1` | 409 bits, `2³⁹ ∣ r−1` (FFT domains up to 2³⁹) |
| `p = (x₀−1)²·r/3 + x₀` | 509 bits, `p ≡ 1 mod 4`, `2³⁷ ∣ p−1` |
| E | `y² = x³ + 1` over 𝔽p |
| twist | M-type `y² = x³ + v` over 𝔽p⁴ |
| tower | `𝔽p²=𝔽p[u]/(u²−10)`, `𝔽p⁴=𝔽p²[v]/(v²−u)`, `𝔽p¹²=𝔽p⁴[w]/(w³−v)`, `𝔽p²⁴=𝔽p¹²[i]/(i²−w)` |
| security | ≈193 bits (STNFS estimate in 2024/1223, `p²⁴` is 12205 bits) |

The seed gives `p ≡ 1 mod 4`, so the usual `u² = −1` tower of BLS24-317 is impossible.
`β = 10` is the smallest `|β|` that makes `v` a non-square non-cube in 𝔽p⁴ *and* gives an
M-type twist (β = −5 gives a D-type twist), so the line and sparse-multiplication code of
gnark-crypto's BLS24-317 applies unchanged.

Since every basis monomial is a power of `i` with `i²⁴ = β` and `24 ∣ p−1`, every Frobenius
coefficient `β^(e(pᵈ−1)/24)` lies in 𝔽p: each Frobenius map is a conjugation followed by one
𝔽p-scalar multiplication per 𝔽p² coefficient.

## What is implemented

Everything gnark-crypto generates for a pairing-friendly curve:

- `fp`, `fr` (Montgomery, amd64 + arm64 assembly for the 8-word `fp`, amd64 for the 7-word `fr`)
- G1/G2 Jacobian and extended-Jacobian arithmetic, GLV scalar multiplication on G1 and G2,
  multi-scalar multiplication, batch operations, compressed serialization
- endomorphism-based subgroup checks (`P + [x₀⁴]ϕ(P) = O` on G1, `ψ(P) = [x₀]P` on G2) and
  cofactor clearing (`[1−x₀]` on G1, Budroni–Pintore on G2)
- optimal ate pairing: multi-Miller loop (52-digit NAF of `x₀`), fixed-argument variant with
  precomputed lines, final exponentiation with the Hayashida–Hayasaka–Teruya hard part
  `3Φ₂₄(p)/r = (x₀−1)²(x₀+p)(x₀²+p²)(x₀⁴+p⁴−1)+3`; exponentiation by `x₀` in the cyclotomic
  subgroup costs 51 squarings (37 of them Karabina-compressed) and 4 multiplications
- hash to G1: SSWU on an isogenous curve + **2-isogeny** (RFC 9380 style)
- hash to G2: Shallue–van de Woestijne over 𝔽p⁴ (RFC 9380 §6.6.1, RFC `sgn0` for 𝔽p⁴)
- `fr/fft` (generator 11), `fr/polynomial`, `fr/iop`, `fr/permutation`, `fr/pedersen`,
  `kzg`, `shplonk`, `fflonk`, `mpcsetup`, `ecdsa`
- MiMC and Poseidon2 over `fr` with an S-box of degree **11**
  (`gcd(5, r−1) = gcd(7, r−1) ≠ 1`); Poseidon2 uses `R_F = 8, R_P = 56`, MiMC 119 rounds

All constants were derived and cross-checked in SageMath (`sage/`).

## Status

- `go test -short ./...` passes on arm64 (Apple M5) and amd64 (under Rosetta), including
  bilinearity, non-degeneracy, `PairingCheck`, fixed-Q vs reference lines, Frobenius vs `x^(pᵈ)`,
  GLV vs double-and-add, ψ eigenvalue, subgroup checks, cofactor clearing, hashing, MSM and
  serialization.
- gnark-crypto generates no fuzz targets for curve packages, so none were run.

### Benchmarks (Apple M5, Go 1.27, `-benchtime=2s`)

| | bls24-509 | bls24-317 | bls12-381 |
|---|---|---|---|
| pairing | 2.92 ms | 0.84 ms | 0.35 ms |
| Miller loop | 0.88 ms | 0.23 ms | 0.16 ms |
| final exponentiation | 1.94 ms | 0.55 ms | 0.19 ms |
| G1 subgroup check | 55 µs | 25 µs | 21 µs |
| G2 subgroup check | 153 µs | 50 µs | 29 µs |
| hash to G1 | 90 µs | 34 µs | 50 µs |
| G1 scalar mul (GLV, 408-bit) | 89 µs | | |
| G2 scalar mul (GLV, 408-bit) | 1.12 ms | | |

The 3.5× gap to BLS24-317 matches the operation-count expectation
((8/5)² ≈ 2.6× per 𝔽p multiplication × 51/32 ≈ 1.6× longer loop).

## Differences from upstream gnark-crypto

This module depends on upstream gnark-crypto
(`v0.22.1-0.20261130121637-f708dfb8e426`) for shared packages. Because the curve is not
registered upstream:

- `ID` is `ecc.UNKNOWN`;
- MiMC and Poseidon2 register through `hash.RegisterCustomHash("MIMC_BLS24_509" / "POSEIDON2_BLS24_509")`;
- the 7- and 8-word shared assembly (`field/asm/element_{7,8}w`) and the `internal/matrix`,
  `internal/hashtesting` helpers are vendored.

`gnark-crypto-patches/` contains the gnark-crypto commits (on top of `f708dfb8e`) that add the
curve to the generator itself (configs, templates, hand-written tower/pairing, registrations),
with the curve registered as `ecc.BLS24_509`.

## Known limitations

- No 𝔽p² assembly: gnark-crypto's 𝔽p² add/sub assembly runs out of registers at 8 words and its
  lazy-reduction multiplication supports at most 6 words, so 𝔽p² uses Go over the 𝔽p assembly.
- No twisted Edwards companion curve over `fr` (a Bandersnatch-like embedded curve could be
  generated with the tools of ePrint 2024/1737).
- Poseidon2/MiMC round numbers are chosen for a 192-bit target from the standard interpolation
  bounds; their `knownDigest` test vectors are regression values from this implementation
  (there is no external reference).
- The G2 hash-to-curve suite is not an RFC 9380 registered suite.
