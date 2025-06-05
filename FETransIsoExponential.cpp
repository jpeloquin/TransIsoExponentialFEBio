#include "FETransIsoExponential.h"

// The ADD_PARAMETER macro defines the actual parameter. It takes three parameters:
// - the variable as defined in the class.
// - a range specifier which defines the valid range of the parameter
// - a string that defines the name of the parameter as it will appear in the input file.
BEGIN_FECORE_CLASS(FETransIsoExponential, FEElasticMaterial)
ADD_PARAMETER(m_α0, FE_RANGE_DONT_CARE(), "a0");
ADD_PARAMETER(m_β, FE_RANGE_DONT_CARE(), "beta");
ADD_PARAMETER(m_α1, FE_RANGE_DONT_CARE(), "a1");
ADD_PARAMETER(m_α3, FE_RANGE_DONT_CARE(), "a3");
ADD_PARAMETER(m_α4, FE_RANGE_DONT_CARE(), "a4");
ADD_PARAMETER(m_α5, FE_RANGE_DONT_CARE(), "a5");
ADD_PARAMETER(m_α6, FE_RANGE_DONT_CARE(), "a6");
ADD_PROPERTY(m_fiber, "fiber");
END_FECORE_CLASS();

FETransIsoExponential::FETransIsoExponential(FEModel* pfem) : FEElasticMaterial(pfem)
{
	m_fiber = nullptr;
}

// This (optional) function is called during initialization. Make sure to always call the base class (usually first).
bool FETransIsoExponential::Init()
{
    // Don't forget the base class initialization first.
    if (FEElasticMaterial::Init() == false) return false;

    m_α2 = 0.5*(m_β - m_α1);
    m_α7 = -0.5*m_α4;

    return true;
}

// This (optional) function is used to validate material parameters. Make sure to always
// call the base class (usually first).
bool FETransIsoExponential::Validate()
{
    if (FEElasticMaterial::Validate() == false) return false;

    // TODO: Verify positive definiteness at zero strain.  As far as I can tell, FEBio
    //  does not perform this check itself for any material, so there is no example to
    //  copy.
    return true;
}


double FETransIsoExponential::StrainEnergyDensity(FEMaterialPoint& mp)
{
	FEElasticMaterialPoint& pt = *mp.ExtractData<FEElasticMaterialPoint>();

	const mat3ds B = pt.LeftCauchyGreen();
	const mat3ds B2 = B.sqr();
	const mat3ds C = pt.RightCauchyGreen();
	const mat3ds C2 = C.sqr();


	const double J = pt.m_J;  // use member instead of mat3d::det(F)


	// Invariants
	const double I1 = B.tr();
	const double I2 = (I1*I1 - B2.tr())*0.5;
	const double I3 = J * J;
	const vec3d a0 = m_fiber->unitVector(mp);
	const mat3ds M0 = dyad(a0);  // n0 ⊗ n0
	const double I4 = M0.dotdot(C);
	const double I5 = M0.dotdot(C2);

	const double W = m_α0
	/ pow(I3, m_β)
	* exp(
		m_α1 * (I1 - 3)
		+ m_α2 * (I2 - 3)
		+ m_α3 * pow(I1 - 3, 2)
		+ m_α4 * (I4 - 1)
		+ m_α5 * pow(I4 - 1, 2)
		+ m_α6 * (I1 - 3) * (I4 - 1)
		+ m_α7 * (I5 - 1)
	);

	return W;
}

// Return the spatial (i.e. Cauchy stress) at the material point which is passed as a
// parameter. The FEMaterialPoint class contains all the state variables of the material
// (and its base classes).
mat3ds FETransIsoExponential::Stress(FEMaterialPoint& mp)
{
    // The FEMaterialPoint classes are stored in a linked list. The specific material
    // point data needed by this function can be accessed using the ExtractData member.
    // We want FEElasticMaterialPoint data since it stores the deformation information
    // that is needed to evaluate the stress.
    FEElasticMaterialPoint& pt = *mp.ExtractData<FEElasticMaterialPoint>();

    const mat3d& F = pt.m_F;  // deformation gradient tensor
    const double J = pt.m_J;  // use member instead of mat3d::det(F)
    const mat3ds B = pt.LeftCauchyGreen();
    // const mat3ds b2 = b.sqr();
    const mat3ds C = pt.RightCauchyGreen();
    const mat3ds Cinv = C.inverse();
    // const mat3ds c2 = c.sqr();
    mat3dd I(1);  // 2nd-order identity tensor

    // Invariants
    const double I1 = B.tr();
    // const double I2 = (I1*I1 - b2.tr())*0.5;
    const double I3 = J * J;
    const vec3d a0 = m_fiber->unitVector(mp);
    const mat3ds M0 = dyad(a0);  // n0 ⊗ n0
    const double I4 = M0.dotdot(C);
    // const double I5 = M0.dotdot(c2);

    // strain energy derivatives: "W1" means ∂W/∂(I_1)
    const double W = StrainEnergyDensity(mp);
    const double W1 = W * (m_α1 + 2*m_α3*(I1-3) + m_α6*(I4-1));
    const double W2 = W * m_α2;
    const double W3 = W * -m_β / I3;
    const double W4 = W * (m_α4 + 2*m_α5*(I4-1) + m_α6*(I1-3));
    const double W5 = W * m_α7;

    // 2nd Piola–Kirchoff stress
    const mat3ds pk2 = 2 * (
      (W1 + I1 * W2) * I - W2 * C
      + I3 * W3 * Cinv
      + W4 * M0 + ((M0 * C) + (C * M0)).sym() * W5);
    mat3ds s = (F * pk2 * F.transpose()).sym() / J;

    return s;
}


// (a dyad6s b)_ijkl = (a_ik b_jl + a_il b_jk)/2 +  (a_jl b_ik + a_il b_jk)/2
inline tens4ds dyad6s(const mat3ds& a, const mat3ds& b)
{
	const int L[21][4] = { { 0, 0, 0, 0},
	{ 0, 0, 1, 1},{ 1, 1, 1, 1},
	{ 0, 0, 2, 2},{ 1, 1, 2, 2},{ 2, 2, 2, 2},
	{ 0, 0, 0, 1},{ 1, 1, 0, 1},{ 2, 2, 0, 1},{ 0, 1, 0, 1},
	{ 0, 0, 1, 2},{ 1, 1, 1, 2},{ 2, 2, 1, 2},{ 0, 1, 1, 2},{ 1, 2, 1, 2 },
	{ 0, 0, 0, 2},{ 1, 1, 0, 2},{ 2, 2, 0, 2},{ 0, 1, 0, 2},{ 1, 2, 0, 2 },{ 0, 2, 0, 2 }};

	tens4ds c;
	for (int n = 0; n < 21; ++n)
	{
		int i = L[n][0];
		int j = L[n][1];
		int k = L[n][2];
		int l = L[n][3];
		c.d[n] = 0.5 * (a(i,k)*b(j,l) + a(i,l)*b(j,k) + a(j,l)*b(i,k) + a(i,l)*b(j,k));
	}
	return c;
}


// Spatial elasticity tangent tensor
tens4ds FETransIsoExponential::Tangent(FEMaterialPoint& mp)
{
    // As in the Stress function, we need the data from the FEElasticMaterialPoint
    // class to calculate the tangent.
    FEElasticMaterialPoint& pt = *mp.ExtractData<FEElasticMaterialPoint>();

    const mat3d& F = pt.m_F;  // deformation gradient tensor
    const double J = pt.m_J;  // use member instead of mat3d::det(F)
    const mat3ds b = pt.LeftCauchyGreen();
    // const mat3ds b2 = b.sqr();
    const mat3ds C = pt.RightCauchyGreen();
    const mat3ds Cinv = C.inverse();
    // const mat3ds c2 = c.sqr();
    mat3dd I(1);  // 2nd-order identity tensor

    // Invariants
    const double I1 = b.tr();
    // const double I2 = (I1*I1 - b2.tr())*0.5;
    const double I3 = J * J;
	const vec3d a0 = m_fiber->unitVector(mp);
    const mat3ds M0 = dyad(a0);  // n0 ⊗ n0
    const double I4 = M0.dotdot(C);
    // const double I5 = M0.dotdot(c2);

    // strain energy derivatives: "W1" means ∂W/∂(I_1)
    const double W = StrainEnergyDensity(mp);
    const double W1 = W * (m_α1 + 2*m_α3*(I1-3) + m_α6*(I4-1));
    const double W2 = W * m_α2;
    const double W3 = W * -m_β / I3;
    const double W4 = W * (m_α4 + 2*m_α5*(I4-1) + m_α6*(I1-3));
    const double W5 = W * m_α7;
    const double W11 = W * 2 * m_α3 + W1 * (m_α1 + 2 * m_α3 * (I1 - 3) + m_α6 * (I4 - 1));
    const double W21 = W2 * (m_α1 + 2 * m_α3 * (I1 - 3) + m_α6 * (I4 - 1));
    const double W22 = m_α2 * W2;
    const double W31 = W3 * (m_α1 + 2 * m_α3 * (I1 - 3) + m_α6 * (I4 - 1));
    const double W32 = m_α3 * W3;
    const double W33 = m_β / pow(I3, 2) * W + -m_β / I3 * W3;
    const double W41 = m_α6 + W4 * (m_α1 + 2 * m_α3 * (I1 - 3) + m_α6 * (I4 - 1));
    const double W42 = m_α2 * W4;
    const double W43 = -m_β / I3 * W4;
    const double W44 = 2 * m_α5 * W + W4 * (m_α4 + 2 * m_α5 * (I4 - 1) + m_α6 * (I1 - 3));
    const double W51 = W4 * (m_α1 + 2 * m_α3 * (I1 - 3) + m_α6 * (I4 - 1));
    const double W52 = m_α2 * W5;
    const double W53 = -m_β / I3 * W5;
    const double W54 = W5 * (m_α4 + 2 * m_α5 * (I4 - 1) + m_α6 * (I1 - 3));
    const double W55 = m_α7 * W5;

    // define identity tensor and some useful
    // dyadic products of the identity tensor.
    const tens4ds Eye4 = dyad1s(I);
    // tens4ds Ix4 = dyad4s(I);  // 1/2 (δ_ik δ_jl + δ_il δ_jk)

    // FEBio offers A_ijkl M_ab δ_la only as sdot(tens4d, mat3d) → tends4d, which
    // complicates evaluating the W5 term.  FEGenericTransIsoHyperelastic.cpp is closest
    // comparison.
    const tens4ds d2dC =
      (W2 + W11 + 2 * I1 * W21 + pow(I1, 2) * W22) * dyad1s(I)
      - (W21 + I1 * W22) * dyad1s(I, C)
      + I3
      * (W31 + I1 * W32)
      * dyad1s(I, Cinv)
      + (W41 + I1 * W42) * dyad1s(I, M0)
      + (W51 + I1 * W52)
      * dyad1s(I, (M0 * C + C * M0).sym())
      + W22 * dyad1s(C)
      - I3 * W32 * dyad1s(C, Cinv)
      - W42 * dyad1s(C, M0)
      - W52 * dyad1s(C, (M0 * C + C * M0).sym())
      + I3 * (W3 + I3 * W33) * dyad1s(Cinv, Cinv)
      + I3 * W43 * dyad1s(Cinv, M0)
      + I3 * W53 * dyad1s(Cinv, (M0 * C + C * M0).sym())
      + W44 * dyad1s(M0)
      + W54 * dyad1s(M0, (M0 * C + C * M0).sym())
      + W55 * dyad1s((M0 * C + C * M0).sym())
      - W2 * Eye4
      - I3 * W3 * dyad4s(Cinv)
      + W5 * dyad6s(I, M0);  // 1/2 (M0_jl δ_ik + M0_jk δ_il +  M0_ik δ_jl + M0_il δ_jk)

    // (a dyad4s b)_ijkl = (a_ik b_jl + a_il b_jk)/2 +  (b_ik a_jl + b_il a_jk)/2
    // (a dyad5s b)_ijkl = (a_ik b_jl + a_il b_jk)/2 +  (a_jl b_ik + a_jk b_il)/2

    // return the elasticity tensor
    return 4 * d2dC;
}
