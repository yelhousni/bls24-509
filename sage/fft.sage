u0 = 2^51+2^44+2^41-2^37+1
r = u0^8 - u0^4 + 1
F = GF(r)
fac = factor(r-1)
print("factors of r-1:", fac)
g = 2
while True:
    if all(F(g)^((r-1)//q) != 1 for q, _ in fac):
        break
    g += 1
k = (r-1).valuation(2)
w = F(g)^((r-1)//2^k)
assert w^(2^(k-1)) == -1
print("gen", g, "k", k)
print("root", ZZ(w))
