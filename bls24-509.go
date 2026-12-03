// Package bls24509 efficient elliptic curve, pairing and hash to curve implementation for bls24-509.
//
// bls24-509: A Barreto--Lynn--Scott curve
//
//	embedding degree k=24
//	seed x₀=2271453584031745 (2⁵¹+2⁴⁴+2⁴¹-2³⁷+1)
//	𝔽r: r=708648599689161471459466787943653619240951859537618830074267893408314654927356685323146006896246305626514902653484400640001 (x₀^8-x₀^4+1)
//	𝔽p: p=1218757810385633581391361480147201530412524081700164747097237886298154378852043622112576130567941493971594216241369472781483030314160300517846445778272257 ((x₀-1)² ⋅ r(x₀)/3+x₀)
//	(E/𝔽p): Y²=X³+1
//	(Eₜ/𝔽p⁴): Y² = X³+v (M-type twist)
//	r ∣ #E(Fp) and r ∣ #Eₜ(𝔽p⁴)
//
// Extension fields tower:
//
//	𝔽p²[u] = 𝔽p/u²-10
//	𝔽p⁴[v] = 𝔽p²/v²-u
//	𝔽p¹²[w] = 𝔽p⁴/w³-v
//	𝔽p²⁴[i] = 𝔽p¹²/i²-w
//
// optimal Ate loop size:
//
//	x₀
//
// Security: estimated 193-bit level following [https://eprint.iacr.org/2024/1223.pdf]
// (r is 409 bits and p²⁴ is 12205 bits)
//
// 2-adicity: 2³⁹ | r-1 (SNARK-friendly seed from ePrint 2024/1223).
//
// # Warning
//
// This code has not been audited and is provided as-is. In particular, there is no security guarantees such as constant time implementation or side-channel attack resistance.
package bls24509

import (
	"math/big"

	"github.com/consensys/gnark-crypto/ecc"
	"github.com/yelhousni/bls24-509/fp"
	"github.com/yelhousni/bls24-509/fr"
	"github.com/yelhousni/bls24-509/internal/fptower"
)

// ID bls509 ID
// ID is ecc.UNKNOWN: bls24-509 is not (yet) registered in gnark-crypto's ecc.ID enum.
const ID = ecc.UNKNOWN

// aCurveCoeff is the a coefficients of the curve Y²=X³+ax+b
var aCurveCoeff fp.Element
var bCurveCoeff fp.Element

// twist
var twist fptower.E4

// bTwistCurveCoeff b coeff of the twist (defined over 𝔽p⁴) curve
var bTwistCurveCoeff fptower.E4

// generators of the r-torsion group, resp. in ker(pi-id), ker(Tr)
var g1Gen G1Jac
var g2Gen G2Jac

var g1GenAff G1Affine
var g2GenAff G2Affine

// point at infinity
var g1Infinity G1Jac
var g2Infinity G2Jac

// optimal Ate loop counter
var LoopCounter [52]int8

// Parameters useful for the GLV scalar multiplication. The third roots define the
// endomorphisms ϕ₁ and ϕ₂ for <G1Affine> and <G2Affine>. lambda is such that <r, ϕ-λ> lies above
// <r> in the ring Z[ϕ]. More concretely it's the associated eigenvalue
// of ϕ₁ (resp ϕ₂) restricted to <G1Affine> (resp <G2Affine>)
// see https://link.springer.com/content/pdf/10.1007/3-540-36492-7_3
var thirdRootOneG1 fp.Element
var thirdRootOneG2 fp.Element
var lambdaGLV big.Int

// glvBasis stores R-linearly independent vectors (a,b), (c,d)
// in ker((u,v) → u+vλ[r]), and their determinant
var glvBasis ecc.Lattice

// g1ScalarMulChoose and g2ScalarmulChoose indicate the bitlength of the scalar
// in scalar multiplication from which it is more efficient to use the GLV
// decomposition. It is computed from the GLV basis and considers the overhead
// for the GLV decomposition. It is heuristic and may change in the future.
var g1ScalarMulChoose, g2ScalarMulChoose int

// ψ o π o ψ⁻¹, where ψ:E → E' is the degree 6 iso defined over 𝔽p¹²
var endo struct {
	u fptower.E4
	v fptower.E4
}

// seed x₀ of the curve
var xGen big.Int

func init() {
	aCurveCoeff.SetUint64(0)
	bCurveCoeff.SetUint64(1)
	// M-twist: b' = b·v = v
	twist.B1.SetOne()
	bTwistCurveCoeff.MulByElement(&twist, &bCurveCoeff)

	// E(1,y)*c, y even
	g1Gen.X.SetString("490112424336106168751125461366845538022698056569070774992885591196310540049877065667463743120545469545586169644315938880686045467563215590505424076680985")
	g1Gen.Y.SetString("1018525456937345815011227959403026545738713099735064077011256073981155650884659410575523880753333274344611510245932248730575359400244346586155039477401051")
	g1Gen.Z.SetOne()

	// E'(1,y)*c', sgn0(y) = 0
	g2Gen.X.B0.SetString("258796184433951511326302774452547035462478451747491434636041041031717881610999847856235629227866389104945578936436299954073890769485704672176257654865538",
		"50730302130463643097114682832528870452684336765052415746217328527114304081908814954947888965200656768178840424921768280212298041046703445979972465395664")
	g2Gen.X.B1.SetString("706229665921350709426038615423266360025789115419952506392026310471028350417878755681934595702240496836396571555717967977529216049589869348391923009189504",
		"923563401883915605315488145351179002451051606052615153918209565158707454373526506024671691173387789173991792505515193542006334180712939525299760795792570")
	g2Gen.Y.B0.SetString("570187337059021248741752801596144612818082981565790820150389376786971984791877639779235326433927817938440589642014563779720836014148178019161603588206349",
		"1069587012008225239071737167300495596171023766586296679499089924142443577092354976689546568793543372093600257569329676661664095498140786484438840235669692")
	g2Gen.Y.B1.SetString("824532605601463783168859021136180846403664806326042491394543990965089634498607626134900893069905131789509997399716392163060720000859710041834862596189773",
		"972033869338482058520471957058971324195625821080846917083134222167623803946705701768069856900108257795199058024463423415402205742712416908493628367196910")
	g2Gen.Z.SetOne()

	g1GenAff.FromJacobian(&g1Gen)
	g2GenAff.FromJacobian(&g2Gen)

	// (X,Y,Z) = (1,1,0)
	g1Infinity.X.SetOne()
	g1Infinity.Y.SetOne()
	g2Infinity.X.SetOne()
	g2Infinity.Y.SetOne()

	thirdRootOneG1.SetString("1609662401583021034152652909631894319161398337446457144805622596589877683190575412847187695460921567890287219862765962115376859479466311681")
	thirdRootOneG2.Square(&thirdRootOneG1)
	lambdaGLV.SetString("26620454535735513459817898032259882382538916009350843412250624", 10) // x₀⁸ mod r
	_r := fr.Modulus()
	ecc.PrecomputeLattice(_r, &lambdaGLV, &glvBasis)
	g1ScalarMulChoose = fr.Bits/16 + max(glvBasis.V1[0].BitLen(), glvBasis.V1[1].BitLen(), glvBasis.V2[0].BitLen(), glvBasis.V2[1].BitLen())
	g2ScalarMulChoose = fr.Bits/32 + max(glvBasis.V1[0].BitLen(), glvBasis.V1[1].BitLen(), glvBasis.V2[0].BitLen(), glvBasis.V2[1].BitLen())

	// ψ(x,y) = (xᵖ·β^(-(p-1)/12), yᵖ·β^(-(p-1)/8)), β = 10
	endo.u.B0.A0.SetString("788378094496177783348946165609301411294077077730641730655993331477814748362852341290862870009841098107128702585603054531411956780596164428279145531278641")
	endo.v.B0.A0.SetString("153527912229740880131361911882398963374590164046353660081658589393825732020975385486964564843122754819390205663994521618731236002847343457911896765434852")

	// 2-NAF decomposition of x₀ little endian
	optimaAteLoop, _ := new(big.Int).SetString("2271453584031745", 10)
	ecc.NafDecomposition(optimaAteLoop, LoopCounter[:])

	// x₀
	xGen.SetString("2271453584031745", 10)

}

// Generators return the generators of the r-torsion group, resp. in ker(pi-id), ker(Tr)
func Generators() (g1Jac G1Jac, g2Jac G2Jac, g1Aff G1Affine, g2Aff G2Affine) {
	g1Aff = g1GenAff
	g2Aff = g2GenAff
	g1Jac = g1Gen
	g2Jac = g2Gen
	return
}

// CurveCoefficients returns the a, b coefficients of the curve equation.
func CurveCoefficients() (a, b fp.Element) {
	return aCurveCoeff, bCurveCoeff
}
