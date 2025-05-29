#pragma once
//=============================================================================
// Transversely isotropic general exponential material from Almeida &
// Spilker 1998.
//
//=============================================================================
#include <FEBioMech/FEElasticMaterial.h>

class FETransIsoExponential final : public FEElasticMaterial
{
public:
	// The constructor is called when an instance of this class is created.
	// All classes registered by the framework must take the FEModel* as the only
	// parameter in the constructor, even if the class does not need it (which most often
	// will be the case). For material classes, the FEModel parameter is passed to the
	// base class in the initialization list.
	explicit FETransIsoExponential(FEModel* pfem);

private:
	// Material parameters
	double m_α0{};
	double m_β{};
	double m_α1{};
	double m_α3{};
	double m_α4{};
	double m_α5{};
	double m_α6{};
	// Derived parameters calculated in Init()
	double m_α2{};
  double m_α7{};
	// Orientation
	FEVec3dValuator* m_fiber;


public:
	double StrainEnergyDensity(FEMaterialPoint& mp) override;

	// This function calculates the spatial (i.e. Cauchy or true) stress.  It takes one
	// parameter, the FEMaterialPoint and returns a mat3ds object which is a symmetric
	// second-order tensor.
	mat3ds Stress(FEMaterialPoint& pt) override;

	// This function calculates the spatial elasticity tangent tensor.  It takes one
	// parameter, the FEMaterialPoint and returns a tens4ds object which is a fourth-order
	// tensor with major and minor symmetries.
	tens4ds Tangent(FEMaterialPoint& pt) override;

	bool UseSecantTangent() override { return false; }

	// This (optional) function can be used to do one-time material initialization,
	// including parameter validation.
	bool Init() override;

	//! This (optional) function can be used to do additional parameter validation.
	//! Although it is recommended to provide valid ranges for all parameters if
	//! additional verification is neccessary, then this can be done here.  Note that
	//! FEBio can call this function multiple times during a run so do any one-time
	//! initialization and validation in Init(). Also note that this function is called
	//! before Init() to make sure that all parameters are valid before initialization.
	bool Validate() override;

	// This macro defines that the class will define a material parameter list.  The
	// material parameter list itself is defined elsewhere (e.g. in the .cpp file.)
	DECLARE_FECORE_CLASS();
};
