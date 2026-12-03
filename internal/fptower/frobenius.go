// Copyright 2020-2025 Consensys Incorporated
// Licensed under the Apache License, Version 2.0. See the LICENSE file for details.

package fptower

import (
	"math/big"

	"github.com/yelhousni/bls24-509/fp"
)

// The tower is 𝔽p² = 𝔽p[u]/(u²-10), 𝔽p⁴ = 𝔽p²[v]/(v²-u), 𝔽p¹² = 𝔽p⁴[w]/(w³-v),
// 𝔽p²⁴ = 𝔽p¹²[i]/(i²-w). Every basis monomial is a power of i, with i²⁴ = β = 10.
// An 𝔽p² coefficient sitting on iᵉ (e = j + 2k + 6m for D_j, C_k, B_m) is mapped by
// the pᵈ-power Frobenius to a^(pᵈ)·iᵉ·β^(e(pᵈ-1)/24). Since 24 | p-1, every
// β^(e(pᵈ-1)/24) lies in 𝔽p, so each Frobenius is a conjugation (odd d) followed
// by one 𝔽p-scalar multiplication per 𝔽p² coefficient.
var frobCoeff1, frobCoeff2, frobCoeff4 [12]fp.Element

func init() {
	p := fp.Modulus()
	one := big.NewInt(1)
	beta := fp.NewElement(10)
	for d, tab := range map[int]*[12]fp.Element{1: &frobCoeff1, 2: &frobCoeff2, 4: &frobCoeff4} {
		var pd, e big.Int
		pd.Exp(p, big.NewInt(int64(d)), nil).Sub(&pd, one).Div(&pd, big.NewInt(24))
		for k := range 12 {
			e.Mul(&pd, big.NewInt(int64(k)))
			tab[k].Exp(beta, &e)
		}
	}
}

// Frobenius sets z in E4 to x^q, returns z
func (z *E4) Frobenius(x *E4) *E4 {
	z.B0.Conjugate(&x.B0)
	z.B1.Conjugate(&x.B1).MulByElement(&z.B1, &frobCoeff1[6])
	return z
}

// Frobenius set z to Frobenius(x), return z
func (z *E24) Frobenius(x *E24) *E24 {
	z.D0.C0.B0.Conjugate(&x.D0.C0.B0)
	z.D0.C0.B1.Conjugate(&x.D0.C0.B1).MulByElement(&z.D0.C0.B1, &frobCoeff1[6])
	z.D0.C1.B0.Conjugate(&x.D0.C1.B0).MulByElement(&z.D0.C1.B0, &frobCoeff1[2])
	z.D0.C1.B1.Conjugate(&x.D0.C1.B1).MulByElement(&z.D0.C1.B1, &frobCoeff1[8])
	z.D0.C2.B0.Conjugate(&x.D0.C2.B0).MulByElement(&z.D0.C2.B0, &frobCoeff1[4])
	z.D0.C2.B1.Conjugate(&x.D0.C2.B1).MulByElement(&z.D0.C2.B1, &frobCoeff1[10])
	z.D1.C0.B0.Conjugate(&x.D1.C0.B0).MulByElement(&z.D1.C0.B0, &frobCoeff1[1])
	z.D1.C0.B1.Conjugate(&x.D1.C0.B1).MulByElement(&z.D1.C0.B1, &frobCoeff1[7])
	z.D1.C1.B0.Conjugate(&x.D1.C1.B0).MulByElement(&z.D1.C1.B0, &frobCoeff1[3])
	z.D1.C1.B1.Conjugate(&x.D1.C1.B1).MulByElement(&z.D1.C1.B1, &frobCoeff1[9])
	z.D1.C2.B0.Conjugate(&x.D1.C2.B0).MulByElement(&z.D1.C2.B0, &frobCoeff1[5])
	z.D1.C2.B1.Conjugate(&x.D1.C2.B1).MulByElement(&z.D1.C2.B1, &frobCoeff1[11])
	return z
}

// frobeniusNoConj multiplies each 𝔽p² coefficient of x on iᵉ by c[e] (no conjugation)
func (z *E24) frobeniusNoConj(x *E24, c *[12]fp.Element) *E24 {
	z.D0.C0.B0 = x.D0.C0.B0
	z.D0.C0.B1.MulByElement(&x.D0.C0.B1, &c[6])
	z.D0.C1.B0.MulByElement(&x.D0.C1.B0, &c[2])
	z.D0.C1.B1.MulByElement(&x.D0.C1.B1, &c[8])
	z.D0.C2.B0.MulByElement(&x.D0.C2.B0, &c[4])
	z.D0.C2.B1.MulByElement(&x.D0.C2.B1, &c[10])
	z.D1.C0.B0.MulByElement(&x.D1.C0.B0, &c[1])
	z.D1.C0.B1.MulByElement(&x.D1.C0.B1, &c[7])
	z.D1.C1.B0.MulByElement(&x.D1.C1.B0, &c[3])
	z.D1.C1.B1.MulByElement(&x.D1.C1.B1, &c[9])
	z.D1.C2.B0.MulByElement(&x.D1.C2.B0, &c[5])
	z.D1.C2.B1.MulByElement(&x.D1.C2.B1, &c[11])
	return z
}

// FrobeniusSquare set z to Frobenius^2(x), return z
func (z *E24) FrobeniusSquare(x *E24) *E24 {
	return z.frobeniusNoConj(x, &frobCoeff2)
}

// FrobeniusQuad set z to Frobenius^4(x), return z
func (z *E24) FrobeniusQuad(x *E24) *E24 {
	return z.frobeniusNoConj(x, &frobCoeff4)
}
