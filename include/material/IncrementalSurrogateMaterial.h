#pragma once

#include "Material.h"

class IncrementalSurrogateUO;

/**
 * Exposes the per-element rates of IncrementalSurrogateUO as AD material properties
 * <prefix>T_dot, <prefix>Y1_dot, <prefix>Y2_dot, <prefix>Y3_dot (K or 1 per time unit), for
 * ADMatBodyForce kernels on temperature, Y1, Y2 and Y3. The rates are explicit (computed from the
 * start-of-step state), so they carry no derivatives.
 */
class IncrementalSurrogateMaterial : public Material
{
public:
  static InputParameters validParams();

  IncrementalSurrogateMaterial(const InputParameters & parameters);

protected:
  virtual void computeQpProperties() override;

  const IncrementalSurrogateUO & _surrogate;
  ADMaterialProperty<Real> & _T_dot;
  ADMaterialProperty<Real> & _Y1_dot;
  ADMaterialProperty<Real> & _Y2_dot;
  ADMaterialProperty<Real> & _Y3_dot;
};
