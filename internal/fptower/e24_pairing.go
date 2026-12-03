package fptower

func (z *E24) nSquare(n int) {
	for range n {
		z.CyclotomicSquare(z)
	}
}

func (z *E24) nSquareCompressed(n int) {
	for range n {
		z.CyclotomicSquareCompressed(z)
	}
}

// Expt set z to x^t in E24 and return z (t is the seed of the curve)
// t = 2⁵¹+2⁴⁴+2⁴¹-2³⁷+1 = (2¹⁴+2⁷+2⁴-1)·2³⁷+1
// x must be in the cyclotomic subgroup.
// Operations: 51 cyclotomic squares, 3 multiplications and 1 conjugation.
func (z *E24) Expt(x *E24) *E24 {
	var result, xInv E24
	xInv.Conjugate(x)

	// x^(2⁷+1)
	result.CyclotomicSquare(x)
	result.nSquare(6)
	result.Mul(&result, x)

	// x^(2¹⁰+2³+1)
	result.nSquare(3)
	result.Mul(&result, x)

	// x^(2¹⁴+2⁷+2⁴-1)
	result.nSquare(4)
	result.Mul(&result, &xInv)

	// x^((2¹⁴+2⁷+2⁴-1)·2³⁷)
	result.nSquareCompressed(37)
	result.DecompressKarabina(&result)

	// x^t
	z.Mul(&result, x)
	return z
}

// MulBy014 multiplication by sparse element (c0, c1, 0, 0, c4, 0)
func (z *E24) MulBy014(c0, c1, c4 *E4) *E24 {

	var a, b E12
	var d E4

	a.Set(&z.D0)
	a.MulBy01(c0, c1)

	b.Set(&z.D1)
	b.MulBy1(c4)
	d.Add(c1, c4)

	z.D1.Add(&z.D1, &z.D0)
	z.D1.MulBy01(c0, &d)
	z.D1.Sub(&z.D1, &a)
	z.D1.Sub(&z.D1, &b)
	z.D0.MulByNonResidue(&b)
	z.D0.Add(&z.D0, &a)

	return z
}

// MulBy01 multiplication by sparse element (c0, c1, 0, 0, 1)
func (z *E24) MulBy01(c0, c1 *E4) *E24 {

	var a, b E12
	var d E4

	a.Set(&z.D0)
	a.MulBy01(c0, c1)

	b.MulByNonResidue(&z.D1)
	d.SetOne().Add(c1, &d)

	z.D1.Add(&z.D1, &z.D0)
	z.D1.MulBy01(c0, &d)
	z.D1.Sub(&z.D1, &a)
	z.D1.Sub(&z.D1, &b)
	z.D0.MulByNonResidue(&b)
	z.D0.Add(&z.D0, &a)

	return z
}

// Mul014By014 multiplication of sparse element (c0,c1,0,0,c4,0) by sparse element (d0,d1,0,0,d4,0)
func Mul014By014(d0, d1, d4, c0, c1, c4 *E4) [5]E4 {
	var z00, tmp, x0, x1, x4, x04, x01, x14 E4
	x0.Mul(c0, d0)
	x1.Mul(c1, d1)
	x4.Mul(c4, d4)
	tmp.Add(c0, c4)
	x04.Add(d0, d4).
		Mul(&x04, &tmp).
		Sub(&x04, &x0).
		Sub(&x04, &x4)
	tmp.Add(c0, c1)
	x01.Add(d0, d1).
		Mul(&x01, &tmp).
		Sub(&x01, &x0).
		Sub(&x01, &x1)
	tmp.Add(c1, c4)
	x14.Add(d1, d4).
		Mul(&x14, &tmp).
		Sub(&x14, &x1).
		Sub(&x14, &x4)

	z00.MulByNonResidue(&x4).
		Add(&z00, &x0)

	return [5]E4{z00, x01, x1, x04, x14}
}

// Mul01By01 multiplication of sparse element (c0,c1,0,0,1,0) by sparse element (d0,d1,0,0,1,0)
func Mul01By01(d0, d1, c0, c1 *E4) [5]E4 {
	var z00, tmp, x0, x1, x4, x04, x01, x14 E4
	x0.Mul(c0, d0)
	x1.Mul(c1, d1)
	x4.SetOne()
	x04.Add(d0, c0)
	tmp.Add(c0, c1)
	x01.Add(d0, d1).
		Mul(&x01, &tmp).
		Sub(&x01, &x0).
		Sub(&x01, &x1)
	x14.Add(d1, c1)

	z00.MulByNonResidue(&x4).
		Add(&z00, &x0)

	return [5]E4{z00, x01, x1, x04, x14}
}

// MulBy01245 multiplies z by an E24 sparse element of the form (x0, x1, x2, 0, x4, x5)
func (z *E24) MulBy01245(x *[5]E4) *E24 {
	var c1, a, b, c, z0, z1 E12
	c0 := &E12{C0: x[0], C1: x[1], C2: x[2]}
	c1.C1 = x[3]
	c1.C2 = x[4]
	a.Add(&z.D0, &z.D1)
	b.Add(c0, &c1)
	a.Mul(&a, &b)
	b.Mul(&z.D0, c0)
	c.Set(&z.D1).MulBy12(&x[3], &x[4])
	z1.Sub(&a, &b)
	z1.Sub(&z1, &c)
	z0.MulByNonResidue(&c)
	z0.Add(&z0, &b)

	z.D0 = z0
	z.D1 = z1

	return z
}
