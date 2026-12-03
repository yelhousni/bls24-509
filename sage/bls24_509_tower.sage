u0 = 2^51+2^44+2^41-2^37+1
r = u0^8 - u0^4 + 1
p = ZZ((u0-1)^2*r/3 + u0)
t = u0 + 1
assert p.is_prime() and r.is_prime()
Fp = GF(p)
# b
for b in range(1, 50):
    E = EllipticCurve(Fp, [0, b])
    P = E.random_point()
    if ((p+1-t)*P).is_zero():
        break
print("b =", b, " #E = p+1-t, h1 bits", ((p+1-t)//r).nbits())
# traces of E over Fp^4
def trace_k(t, p, k):
    a, b_ = 2, t
    for _ in range(k-1):
        a, b_ = b_, t*b_ - p*a
    return b_
t4 = trace_k(t, p, 4)
f4sq = (4*p^4 - t4^2)
assert f4sq % 3 == 0 and ((f4sq//3)).is_square()
f4 = sqrt(ZZ(f4sq//3))
cands = [p^4 + 1 - T for T in [t4, -t4, (t4+3*f4)//2, (t4-3*f4)//2, -(t4+3*f4)//2, -(t4-3*f4)//2]]
N2 = [N for N in cands if N % r == 0]
print("orders of sextic twists divisible by r:", len(N2))
res = []
for beta in sorted([-k for k in range(1, 30)] + list(range(2, 30)), key=abs):
    if Fp(beta).is_square() or Fp(-beta).is_square() and False: pass
    if Fp(beta).is_square(): continue
    if (Fp(-beta))^((p-1)//3) == 1: continue   # -beta must be a non-cube
    R.<X> = Fp[]
    if not (X^24 - beta).is_irreducible(): continue
    F4.<vv> = GF(p^4, modulus=X^4 - beta)
    # sanity: v nonsquare, noncube in F4
    e = p^4 - 1
    assert vv^(e//2) != 1 and vv^(e//3) != 1
    typ = None
    for name, bt in [("M", b*vv), ("D", b/vv)]:
        Et = EllipticCurve(F4, [0, bt])
        Q = Et.random_point()
        for N in N2:
            if (N*Q).is_zero():
                typ = (name, N); break
        if typ: break
    res.append((beta, typ[0]))
    print("beta =", beta, "twist", typ[0])
    if len(res) >= 10: break
