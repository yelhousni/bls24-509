seeds = {
 "BLS24-509 [CLN11] u=-2^51-2^28+2^11-1": -2^51-2^28+2^11-1,
 "BLS24-505 (SNARK) u=-2^51+2^49+2^44+2^35+1": -2^51+2^49+2^44+2^35+1,
 "BLS24-509 (SNARK) u=2^51+2^44+2^41-2^37+1": 2^51+2^44+2^41-2^37+1,
 "BLS12-381 u=-0xd201000000010000": -0xd201000000010000,
}
for name,u in seeds.items():
    k = 12 if "BLS12" in name else 24
    r = cyclotomic_polynomial(k)(u)
    p = ZZ((u-1)^2 * r / 3 + u)
    t = u+1
    E = EllipticCurve(GF(p),[0,1]) if k==24 else None
    print(name)
    print("  p bits", p.nbits(), "prime", p.is_prime(), " p mod 3 =", p%3, " p mod 4 =", p%4)
    print("  r bits", r.nbits(), "prime", r.is_prime())
    print("  v2(p-1) =", (p-1).valuation(2), "  v2(r-1) =", (r-1).valuation(2))
    print("  64-bit limbs p:", ceil(p.nbits()/64), " r:", ceil(r.nbits()/64))
    # sanity: embedding degree
    print("  embedding degree check: ord of p mod r =", Mod(p,r).multiplicative_order() if r.is_prime() else None)
