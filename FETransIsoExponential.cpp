#include "FETransIsoExponential.h"
#include <iostream>
#include <ostream>
#include <iomanip>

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


inline std::ostream& operator<<(std::ostream& os, const vec3d& v)
{
	os << "(" << v.x << ", " << v.y << ", " << v.z << ")";
	return os;
}

inline std::ostream& operator<<(std::ostream& os, const mat3d& m)
{
	os << "[[" << m(0, 0) << ", " << m(0, 1) << ", " << m(0, 2) << "],\n"
	   << " [" << m(1, 0) << ", " << m(1, 1) << ", " << m(1, 2) << "],\n"
	   << " [" << m(2, 0) << ", " << m(2, 1) << ", " << m(2, 2) << "]]";
	return os;
}

inline std::ostream& operator<<(std::ostream& os, const tens4ds& C)
{
    os << std::fixed << std::setprecision(7);  // consistent formatting

    for (int i = 0; i < 6; ++i)
    {
        os << "[";
        for (int j = 0; j < 6; ++j)
        {
            os << std::setw(12) << C(i, j);
            if (j < 5) os << ", ";
        }
        os << "]";
        if (i < 5) os << "\n";
    }

    return os;
}

inline std::ostream& operator<<(std::ostream& os, const tens4d& T)
{
    double mat[9][9];
    const_cast<tens4d&>(T).extract(mat);  // `extract` is non-const

    os << std::fixed << std::setprecision(6);

    for (int i = 0; i < 9; ++i)
    {
        os << "[";
        for (int j = 0; j < 9; ++j)
        {
            os << std::setw(12) << mat[i][j];
            if (j < 8) os << ", ";
        }
        os << "]";
        if (i < 8) os << "\n";
    }

    return os;
}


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
	const double I2 = 0.5*(I1*I1 - B2.tr());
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
    const mat3ds C = pt.RightCauchyGreen();
    const mat3ds Cinv = C.inverse();
    mat3dd I(1);  // 2nd-order identity tensor

    // Invariants
    const double I1 = B.tr();
    const double I3 = J * J;
    const vec3d a0 = m_fiber->unitVector(mp);
    const mat3ds M0 = dyad(a0);  // n0 ⊗ n0
    const double I4 = M0.dotdot(C);

    // strain energy derivatives: "W1" means ∂W/∂(I_1)
    const double W = StrainEnergyDensity(mp);
    const double W1 = W * (m_α1 + 2*m_α3*(I1-3) + m_α6*(I4-1));
    const double W2 = W * m_α2;
    const double W3 = W * -m_β / I3;
    const double W4 = W * (m_α4 + 2*m_α5*(I4-1) + m_α6*(I1-3));
    const double W5 = W * m_α7;

    // 2nd Piola–Kirchoff stress
    const mat3ds pk2 =
      2 * (
           (W1 + I1 * W2) * I
           - W2 * C
           + I3 * W3 * Cinv
           + W4 * M0
           + W5 * ((M0 * C) + (C * M0)).sym()
           );
    mat3ds s = (F * pk2 * F.transpose()).sym() / J;

    return s;
}

// Spatial elasticity tangent tensor
tens4ds FETransIsoExponential::Tangent(FEMaterialPoint& mp)
{
    // As in the Stress function, we need the data from the FEElasticMaterialPoint
    // class to calculate the tangent.
    FEElasticMaterialPoint& pt = *mp.ExtractData<FEElasticMaterialPoint>();

    const double J = pt.m_J;  // use member instead of mat3d::det(F)
    const mat3d F = pt.m_F;
    const mat3ds B = pt.LeftCauchyGreen();
    const mat3ds B2 = B.sqr();
    const mat3ds C = pt.RightCauchyGreen();
    const mat3ds Cinv = C.inverse();

    // Invariants
    const double I1 = C.tr();
    const double I3 = J * J;
    const vec3d a0 = m_fiber->unitVector(mp);
    vec3d a = pt.m_F * a0;
    const double lam = a.unit();
    const double I4 = lam*lam;
    const mat3ds M0 = dyad(a0);  // n0 ⊗ n0

    // strain energy derivatives: "W1" means ∂W/∂(I_1)
    const double W = StrainEnergyDensity(mp);
    const double W1 = W * (m_α1 + 2 * m_α3 * (I1 - 3) + m_α6 * (I4 - 1));
    const double W2 = W * m_α2;
    const double W3 = W * -m_β / I3;
    const double W4 = W * (m_α4 + 2 * m_α5 * (I4 - 1) + m_α6 * (I1 - 3));
    const double W5 = W * m_α7;
    const double W11 = W * 2 * m_α3 + W1 * (m_α1 + 2 * m_α3 * (I1 - 3) + m_α6 * (I4 - 1));
    const double W21 = W2 * (m_α1 + 2 * m_α3 * (I1 - 3) + m_α6 * (I4 - 1));
    const double W22 = m_α2 * W2;
    const double W31 = W3 * (m_α1 + 2 * m_α3 * (I1 - 3) + m_α6 * (I4 - 1));
    const double W32 = m_α2 * W3;
    const double W33 = -m_β * (W3 / I3 - W / pow(I3, 2));
    const double W41 = W4 * W1 / W + m_α6 * W;
    const double W42 = m_α2 * W4;
    const double W43 = -m_β / I3 * W4;
    const double W44 = 2 * m_α5 * W + W4 * (m_α4 + 2 * m_α5 * (I4 - 1) + m_α6 * (I1 - 3));
    const double W51 = W1 * W5 / W;
    const double W52 = m_α2 * W5;
    const double W53 = -m_β / I3 * W5;
    const double W54 = W5 * (m_α4 + 2 * m_α5 * (I4 - 1) + m_α6 * (I1 - 3));
    const double W55 = m_α7 * W5;

    // define identity tensor and some of its dyadic products
    const mat3dd I(1);  // 2nd-order identity tensor
    const tens4ds IoI = dyad4s(I);  // 1/2 (δ_ik δ_jl + δ_il δ_jk)
    const tens4ds Cinv_o_Cinv = 0.5 * dyad4s(Cinv, Cinv);

    const tens4ds cm = 4 *
      (
       (W2 + W11 + 2 * I1 * W21 + pow(I1, 2) * W22) * dyad1s(I)
       - (W21 + I1 * W22) * dyad1s(C, I)
       + I3 * (W31 + I1 * W32) * dyad1s(I, Cinv)
       + (W41 + I1 * W42) * dyad1s(I, M0)
       + (W51 + I1 * W52) * dyad1s(I, (M0 * C + C * M0).sym())
       + W22 * dyad1s(C)
       - I3 * W32 * dyad1s(C, Cinv)
       - W42 * dyad1s(C, M0)
       - W52 * dyad1s(C, (M0 * C + C * M0).sym())
       + I3 * (W3 + I3 * W33) * dyad1s(Cinv)
       + I3 * W43 * dyad1s(Cinv, M0)
       + I3 * W53 * dyad1s(Cinv, (M0 * C + C * M0).sym())
       + W44 * dyad1s(M0)
       + W54 * dyad1s(M0, (M0 * C + C * M0).sym())
       - W2 * IoI
       - I3 * W3 * Cinv_o_Cinv
       + W55 * dyad1s((M0 * C + C * M0).sym())
       + W5 * 0.5 * (dyad4s(M0, I) + dyad4s(I, M0))
       );
    const tens4d l = dyad2(pt.m_F, pt.m_F);
    const tens4d r = dyad2(pt.m_F.transpose(), pt.m_F.transpose());
    // unclear to me why FEBio needs the transpose()
    const tens4ds cs = ddot(l, ddot(cm / J, r).transpose()).supersymm();
    return cs;
}
