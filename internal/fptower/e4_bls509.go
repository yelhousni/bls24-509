// Copyright 2020-2025 Consensys Incorporated
// Licensed under the Apache License, Version 2.0. See the LICENSE file for details.

package fptower

// MulBybTwistCurveCoeff multiplies by b' = v (M-twist Y² = X³ + v)
func (z *E4) MulBybTwistCurveCoeff(x *E4) *E4 {
	return z.MulByNonResidue(x)
}
