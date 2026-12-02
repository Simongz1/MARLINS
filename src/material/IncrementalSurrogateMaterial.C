#include "IncrementalSurrogateMaterial.h"
#include "IncrementalSurrogateUO.h"

registerMooseObject("mlApp", IncrementalSurrogateMaterial);

InputParameters
IncrementalSurrogateMaterial::validParams()
{
  InputParameters params = Material::validParams();
  params.addClassDescription("Rates of T, Y1, Y2, Y3 from IncrementalSurrogateUO as material properties.");
  params.addRequiredParam<UserObjectName>("surrogate", "The IncrementalSurrogateUO");
  params.addParam<std::string>("prefix", "inc_", "Prefix of the property names");
  return params;
}

IncrementalSurrogateMaterial::IncrementalSurrogateMaterial(const InputParameters & parameters)
  : Material(parameters),
    _surrogate(getUserObject<IncrementalSurrogateUO>("surrogate")),
    _T_dot(declareADProperty<Real>(getParam<std::string>("prefix") + "T_dot")),
    _Y1_dot(declareADProperty<Real>(getParam<std::string>("prefix") + "Y1_dot")),
    _Y2_dot(declareADProperty<Real>(getParam<std::string>("prefix") + "Y2_dot")),
    _Y3_dot(declareADProperty<Real>(getParam<std::string>("prefix") + "Y3_dot"))
{
}

void
IncrementalSurrogateMaterial::computeQpProperties()
{
  _T_dot[_qp] = _surrogate.rate(_current_elem, 0);
  _Y1_dot[_qp] = _surrogate.rate(_current_elem, 1);
  _Y2_dot[_qp] = _surrogate.rate(_current_elem, 2);
  _Y3_dot[_qp] = _surrogate.rate(_current_elem, 3);
}
