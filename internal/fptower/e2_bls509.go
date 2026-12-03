// Copyright 2020-2025 Consensys Incorporated
// Licensed under the Apache License, Version 2.0. See the LICENSE file for details.

package fptower

import "github.com/yelhousni/bls24-509/fp"

// 𝔽p² = 𝔽p[u]/(u² - β) with β = 10.

// betaInv = 1/10 mod p
var betaInv fp.Element

func init() {
	var ten fp.Element
	ten.SetUint64(10)
	betaInv.Inverse(&ten)
}

// mulByBeta sets x to 10·x
func mulByBeta(x *fp.Element) {
	fp.MulBy5(x)
	x.Double(x)
}

func mulGenericE2(z, x, y *E2) {
	var a, b, c fp.Element
	a.Add(&x.A0, &x.A1)
	b.Add(&y.A0, &y.A1)
	a.Mul(&a, &b)
	b.Mul(&x.A0, &y.A0)
	c.Mul(&x.A1, &y.A1)
	z.A1.Sub(&a, &b).Sub(&z.A1, &c)
	mulByBeta(&c)
	z.A0.Add(&c, &b)
}

// Mul sets z to the E2-product of x,y, returns z
func (z *E2) Mul(x, y *E2) *E2 {
	mulGenericE2(z, x, y)
	return z
}

// Square sets z to the E2-product of x,x returns z
func (z *E2) Square(x *E2) *E2 {
	// algo 22 https://eprint.iacr.org/2010/354.pdf
	// c0 = (a0+a1)(a0+βa1) - (1+β)a0a1, c1 = 2a0a1
	var c0, c2, ab fp.Element
	c0 = x.A1
	mulByBeta(&c0)
	c2.Add(&c0, &x.A0)
	c0.Add(&x.A0, &x.A1)
	c0.Mul(&c0, &c2)
	ab.Mul(&x.A0, &x.A1)
	z.A1.Double(&ab)
	// 11·ab = 10·ab + ab
	c2 = ab
	mulByBeta(&c2)
	c2.Add(&c2, &ab)
	z.A0.Sub(&c0, &c2)
	return z
}

// MulByNonResidue multiplies a E2 by u: (a0 + a1·u)·u = β·a1 + a0·u
func (z *E2) MulByNonResidue(x *E2) *E2 {
	z.A0, z.A1 = x.A1, x.A0
	mulByBeta(&z.A0)
	return z
}

// MulByNonResidueInv multiplies a E2 by u⁻¹: (a0 + a1·u)·u⁻¹ = a1 + (a0/β)·u
func (z *E2) MulByNonResidueInv(x *E2) *E2 {
	a := x.A1
	z.A1.Mul(&x.A0, &betaInv)
	z.A0 = a
	return z
}

// Inverse sets z to the E2-inverse of x, returns z
func (z *E2) Inverse(x *E2) *E2 {
	// Algorithm 8 from https://eprint.iacr.org/2010/354.pdf
	var t0, t1 fp.Element
	t0.Square(&x.A0)
	t1.Square(&x.A1)
	mulByBeta(&t1)
	t0.Sub(&t0, &t1)
	t1.Inverse(&t0)
	z.A0.Mul(&x.A0, &t1)
	z.A1.Mul(&x.A1, &t1).Neg(&z.A1)
	return z
}

// norm sets x to the norm of z: a0² - β·a1²
func (z *E2) norm(x *fp.Element) {
	var tmp fp.Element
	tmp.Square(&z.A1)
	mulByBeta(&tmp)
	x.Square(&z.A0).Sub(x, &tmp)
}

// squareGenericE2 is the schoolbook square (a0² + β·a1²) + (2·a0·a1)·u, used as a
// reference for Square in tests.
func squareGenericE2(z, x *E2) *E2 {
	var a, b fp.Element
	a.Square(&x.A0)
	b.Square(&x.A1)
	mulByBeta(&b)
	b.Add(&a, &b)
	z.A1.Mul(&x.A0, &x.A1).Double(&z.A1)
	z.A0 = b
	return z
}
