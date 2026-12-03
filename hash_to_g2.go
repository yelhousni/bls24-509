// Copyright 2020-2025 Consensys Incorporated
// Licensed under the Apache License, Version 2.0. See the LICENSE file for details.

package bls24509

import (
	"github.com/yelhousni/bls24-509/fp"
	"github.com/yelhousni/bls24-509/internal/fptower"
)

// Shallue–van de Woestijne constants for E'(𝔽p⁴): Y² = X³ + v (RFC 9380 §6.6.1)
// Z is found with find_z_svdw; c1 = g(Z), c2 = -Z/2,
// c3 = sqrt(-g(Z)·3Z²) with sgn0(c3) = 0, c4 = -4g(Z)/(3Z²).
var svdwZ, svdwC1, svdwC2, svdwC3, svdwC4 fptower.E4

func init() {
	z, c1, c2, c3, c4 := &svdwZ, &svdwC1, &svdwC2, &svdwC3, &svdwC4
	z.B0.SetString("1", "0")
	z.B1.SetString("0", "0")
	c1.B0.SetString("1", "0")
	c1.B1.SetString("1", "0")
	c2.B0.SetString("609378905192816790695680740073600765206262040850082373548618943149077189426021811056288065283970746985797108120684736390741515157080150258923222889136128", "0")
	c2.B1.SetString("0", "0")
	c3.B0.SetString("832958425469556347911272301728703275667960916431290291280590666198572516977603982641740861108931067862115261881494139739201141966666736193500092155160518", "436310411481292074145741585884079274666223208512193746719334463704562652191577186639571062179597837324961049723637555736032219166429908165265816117500815")
	c3.B1.SetString("608097234450319331181373098666068714480152144059244223549610579920297441272662024765297025940341141736199971439344456734024344340351055401001431252446942", "287639614304101352969198924611282826035926673877004385105271948274905876481168969542756177475620988720894715591928533834494909986747067676014741458794332")
	c4.B0.SetString("406252603461877860463787160049067176804174693900054915699079295432718126284014540704192043522647164657198072080456490927161010104720100172615481926090751", "0")
	c4.B1.SetString("406252603461877860463787160049067176804174693900054915699079295432718126284014540704192043522647164657198072080456490927161010104720100172615481926090751", "0")
}

// g2Sgn0 is the RFC 9380 sgn0 for 𝔽p⁴ with coefficients ordered
// (B0.A0, B0.A1, B1.A0, B1.A1).
func g2Sgn0(z *fptower.E4) uint64 {
	coeffs := [4]*fp.Element{&z.B0.A0, &z.B0.A1, &z.B1.A0, &z.B1.A1}
	sign, zero := uint64(0), uint64(1)
	for _, c := range coeffs {
		b := c.Bits()
		s := b[0] & 1
		var isZero uint64
		if c.IsZero() {
			isZero = 1
		}
		sign |= zero & s
		zero &= isZero
	}
	return sign
}

// MapToCurve2 implements the Shallue and van de Woestijne map to E'(𝔽p⁴)
// (RFC 9380 §6.6.1, straight-line version).
func MapToCurve2(u *fptower.E4) G2Affine {
	var res G2Affine
	var tv1, tv2, tv3, tv4, one, x1, gx1, x2, gx2, x3, x, gx, y fptower.E4
	one.SetOne()
	tv1.Square(u).Mul(&tv1, &svdwC1)
	tv2.Add(&one, &tv1)
	tv1.Sub(&one, &tv1)
	tv3.Mul(&tv1, &tv2).Inverse(&tv3)
	tv4.Mul(u, &tv1).Mul(&tv4, &tv3).Mul(&tv4, &svdwC3)
	x1.Sub(&svdwC2, &tv4)
	gx1.Square(&x1).Mul(&gx1, &x1).Add(&gx1, &bTwistCurveCoeff)
	e1 := gx1.Legendre() >= 0
	x2.Add(&svdwC2, &tv4)
	gx2.Square(&x2).Mul(&gx2, &x2).Add(&gx2, &bTwistCurveCoeff)
	e2 := gx2.Legendre() >= 0 && !e1
	x3.Square(&tv2).Mul(&x3, &tv3).Square(&x3).Mul(&x3, &svdwC4).Add(&x3, &svdwZ)
	x.Set(&x3)
	if e1 {
		x.Set(&x1)
	}
	if e2 {
		x.Set(&x2)
	}
	gx.Square(&x).Mul(&gx, &x).Add(&gx, &bTwistCurveCoeff)
	y.Sqrt(&gx)
	if g2Sgn0(u) != g2Sgn0(&y) {
		y.Neg(&y)
	}
	res.X.Set(&x)
	res.Y.Set(&y)
	return res
}

// MapToG2 invokes the SVDW map, and guarantees that the result is in G2
func MapToG2(u fptower.E4) G2Affine {
	res := MapToCurve2(&u)
	res.ClearCofactor(&res)
	return res
}

// EncodeToG2 hashes a message to a point on the G2 curve using the SVDW map.
// It is faster than HashToG2, but the result is not uniformly distributed. Unsuitable as a random oracle.
// dst stands for "domain separation tag", a string unique to the construction using the hash function
// https://www.rfc-editor.org/rfc/rfc9380.html#name-roadmap
func EncodeToG2(msg, dst []byte) (G2Affine, error) {
	var res G2Affine
	u, err := fp.Hash(msg, dst, 4)
	if err != nil {
		return res, err
	}
	var t fptower.E4
	t.B0.A0.Set(&u[0])
	t.B0.A1.Set(&u[1])
	t.B1.A0.Set(&u[2])
	t.B1.A1.Set(&u[3])
	res = MapToG2(t)
	return res, nil
}

// HashToG2 hashes a message to a point on the G2 curve using the SVDW map.
// Slower than EncodeToG2, but usable as a random oracle.
// dst stands for "domain separation tag", a string unique to the construction using the hash function
// https://www.rfc-editor.org/rfc/rfc9380.html#name-roadmap
func HashToG2(msg, dst []byte) (G2Affine, error) {
	var res G2Affine
	u, err := fp.Hash(msg, dst, 8)
	if err != nil {
		return res, err
	}
	var u0, u1 fptower.E4
	u0.B0.A0.Set(&u[0])
	u0.B0.A1.Set(&u[1])
	u0.B1.A0.Set(&u[2])
	u0.B1.A1.Set(&u[3])
	u1.B0.A0.Set(&u[4])
	u1.B0.A1.Set(&u[5])
	u1.B1.A0.Set(&u[6])
	u1.B1.A1.Set(&u[7])
	Q0 := MapToCurve2(&u0)
	Q1 := MapToCurve2(&u1)
	var _Q0, _Q1 G2Jac
	_Q0.FromAffine(&Q0)
	_Q1.FromAffine(&Q1)
	_Q1.AddAssign(&_Q0)
	_Q1.ClearCofactor(&_Q1)
	res.FromJacobian(&_Q1)
	return res, nil
}
