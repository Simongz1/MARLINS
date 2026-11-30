#include "IncrementalSurrogateUO.h"

#include "MooseMesh.h"
#include "libmesh/mesh_tools.h"

#include <cmath>

#ifdef MOOSE_LIBTORCH_ENABLED
#include <torch/torch.h>
#endif

registerMooseObject("mlApp", IncrementalSurrogateUO);

InputParameters
IncrementalSurrogateUO::validParams()
{
  InputParameters params = ElementUserObject::validParams();
  params.addClassDescription("Advances T, Y1, Y2, Y3 on a structured mesh with the incremental kinetics "
                             "surrogate (TorchScript), replacing conduction and reaction.");
  params.addRequiredCoupledVar("temperature", "Temperature (CONSTANT MONOMIAL), K");
  params.addRequiredCoupledVar("Y1", "Unreacted mass fraction (CONSTANT MONOMIAL)");
  params.addRequiredCoupledVar("Y2", "Intermediate mass fraction (CONSTANT MONOMIAL)");
  params.addRequiredCoupledVar("Y3", "Product mass fraction (CONSTANT MONOMIAL)");
  params.addRequiredParam<FileName>("model_file", "TorchScript file from ml/export_torchscript.py");
  params.addRequiredParam<unsigned int>("nx", "Elements along x (structured mesh)");
  params.addRequiredParam<unsigned int>("ny", "Elements along y (structured mesh)");
  params.addParam<Real>("length_scale", 1000.0, "Nanometres per mesh length unit (1000 for um)");
  params.addParam<Real>("time_scale", 1.0, "Nanoseconds per time unit");
  params.addParam<unsigned int>("num_threads", 1, "Torch intra-op threads on rank 0");
  params.addCoupledVar("mask",
                       "Optional: elements with mask < mask_threshold get zero rates (they still "
                       "enter the network as neighbours)");
  params.addParam<Real>("mask_threshold", 0.5, "Threshold for mask");
  params.addCoupledVar("window_indicator",
                       "Optional switch: elements with window_indicator >= window_threshold get zero rates, "
                       "e.g. an aux copy of indicator_surrogate, so the surrogate takes over when the "
                       "MISTERnet window closes");
  params.addParam<Real>("window_threshold", 0.5, "Threshold for window_indicator");
  params.addParam<bool>("clamp_species", true, "Clamp the network's Y inputs to [0, 1]");
  ExecFlagEnum & exec = params.set<ExecFlagEnum>("execute_on");
  exec = EXEC_TIMESTEP_BEGIN;
  return params;
}

IncrementalSurrogateUO::IncrementalSurrogateUO(const InputParameters & parameters)
  : ElementUserObject(parameters),
    _nx(getParam<unsigned int>("nx")),
    _ny(getParam<unsigned int>("ny")),
    _n(_nx * _ny),
    _length_scale(getParam<Real>("length_scale")),
    _time_scale(getParam<Real>("time_scale")),
    _num_threads(getParam<unsigned int>("num_threads")),
    _mask_threshold(getParam<Real>("mask_threshold")),
    _clamp_species(getParam<bool>("clamp_species")),
    _T_old(coupledValueOld("temperature")),
    _Y1_old(coupledValueOld("Y1")),
    _Y2_old(coupledValueOld("Y2")),
    _Y3_old(coupledValueOld("Y3")),
    _mask(isCoupled("mask") ? &coupledValue("mask") : nullptr),
    _inactive(isCoupled("window_indicator") ? &coupledValue("window_indicator") : nullptr),
    _inactive_threshold(getParam<Real>("window_threshold")),
    _xmin(0),
    _ymin(0),
    _hx(0),
    _hy(0),
    _ready(false)
{
#ifdef MOOSE_LIBTORCH_ENABLED
  if (processor_id() == 0)
  {
    _model = std::make_shared<Moose::TorchScriptModule>(getParam<FileName>("model_file"));
    _model->eval();
    torch::set_num_threads(_num_threads);
  }
#else
  mooseError("IncrementalSurrogateUO needs MOOSE configured with --with-libtorch");
#endif
}

void
IncrementalSurrogateUO::initialSetup()
{
  buildIndex();
}

void
IncrementalSurrogateUO::buildIndex()
{
  // Reference (undisplaced) mesh; materials and species live on reference geometry
  const auto & mesh = _fe_problem.mesh().getMesh();
  const auto box = MeshTools::create_bounding_box(mesh);
  _xmin = box.min()(0);
  _ymin = box.min()(1);
  _hx = (box.max()(0) - _xmin) / _nx;
  _hy = (box.max()(1) - _ymin) / _ny;
  if (_hx <= 0 || _hy <= 0)
    paramError("nx", "the mesh bounding box is degenerate");

  _index.clear();
  std::vector<unsigned int> hits(_n, 0);
  for (const auto * elem : mesh.active_element_ptr_range())
  {
    const Point c = elem->vertex_average();
    const long i = std::lround(std::floor((c(0) - _xmin) / _hx));
    const long j = std::lround(std::floor((c(1) - _ymin) / _hy));
    if (i < 0 || j < 0 || i >= long(_nx) || j >= long(_ny))
      mooseError("IncrementalSurrogateUO: element ", elem->id(), " at ", c, " lies outside the ", _nx,
                 " x ", _ny, " grid");
    const unsigned int k = i * _ny + j;
    _index[elem->id()] = k;
    hits[k]++;
  }
  // On a replicated mesh every rank sees every element: check the grid is covered exactly once
  if (mesh.is_replicated())
  {
    if (mesh.n_active_elem() != _n)
      paramError("nx", "the mesh has ", mesh.n_active_elem(), " active elements, not nx * ny = ", _n,
                 " (adaptivity and non-uniform meshes are not supported)");
    for (unsigned int k = 0; k < _n; ++k)
      if (hits[k] != 1)
        mooseError("IncrementalSurrogateUO: grid cell ", k, " holds ", hits[k],
                   " elements; the mesh must be a uniform nx x ny QUAD4 grid");
  }
}

unsigned int
IncrementalSurrogateUO::gridIndex(const Elem * elem) const
{
  const auto it = _index.find(elem->id());
  if (it == _index.end())
    mooseError("IncrementalSurrogateUO: element ", elem->id(), " is not on the grid");
  return it->second;
}

void
IncrementalSurrogateUO::initialize()
{
  _state.assign(6 * _n, 0.0);
}

void
IncrementalSurrogateUO::execute()
{
  const unsigned int k = gridIndex(_current_elem);
  // CONSTANT MONOMIAL: every quadrature point holds the element value
  _state[k] = _T_old[0];
  _state[_n + k] = _Y1_old[0];
  _state[2 * _n + k] = _Y2_old[0];
  _state[3 * _n + k] = _Y3_old[0];
  const bool masked = _mask && (*_mask)[0] < _mask_threshold;
  const bool switched_off = _inactive && (*_inactive)[0] >= _inactive_threshold;
  _state[4 * _n + k] = (masked || switched_off) ? 0.0 : 1.0;
  _state[5 * _n + k] = 1.0;
}

void
IncrementalSurrogateUO::threadJoin(const UserObject & y)
{
  const auto & other = static_cast<const IncrementalSurrogateUO &>(y);
  for (std::size_t m = 0; m < _state.size(); ++m)
    _state[m] += other._state[m];
}

void
IncrementalSurrogateUO::finalize()
{
  // every element is owned by exactly one rank: a sum assembles the grid everywhere
  gatherSum(_state);

  const Real dt = _fe_problem.dt();
  _rates.assign(4 * _n, 0.0);

  unsigned int bad = 0;
  if (processor_id() == 0)
  {
    for (unsigned int k = 0; k < _n; ++k)
      if (std::abs(_state[5 * _n + k] - 1.0) > 1e-12)
        mooseError("IncrementalSurrogateUO: grid cell ", k, " was filled ", _state[5 * _n + k],
                   " times; check nx, ny against the mesh");

#ifdef MOOSE_LIBTORCH_ENABLED
    // input (1, 7, nx, ny): Y1, Y2, Y3, T, dt [ns], hx [nm], hy [nm]
    std::vector<double> x(7 * _n);
    for (unsigned int k = 0; k < _n; ++k)
    {
      for (unsigned int s = 0; s < 3; ++s)
      {
        Real y = _state[(1 + s) * _n + k];
        x[s * _n + k] = _clamp_species ? std::min(1.0, std::max(0.0, y)) : y;
      }
      x[3 * _n + k] = _state[k];
      x[4 * _n + k] = dt * _time_scale;
      x[5 * _n + k] = _hx * _length_scale;
      x[6 * _n + k] = _hy * _length_scale;
    }
    torch::NoGradGuard no_grad;
    const auto input =
        torch::from_blob(x.data(), {1, 7, long(_nx), long(_ny)}, torch::kFloat64).clone();
    const auto output = _model->forward(input).to(torch::kFloat64).contiguous();
    if (output.numel() != 4 * long(_n))
      mooseError("IncrementalSurrogateUO: the model returned ", output.numel(), " values, expected ",
                 4 * _n);
    const double * out = output.data_ptr<double>();

    // output channels Y1, Y2, Y3, T -> rates T, Y1, Y2, Y3 relative to the unclamped old values
    for (unsigned int k = 0; k < _n; ++k)
    {
      const bool active = _state[4 * _n + k] > 0.5;
      const Real new_vals[4] = {out[3 * _n + k], out[k], out[_n + k], out[2 * _n + k]};
      bool finite = true;
      for (unsigned int c = 0; c < 4; ++c)
        finite = finite && std::isfinite(new_vals[c]);
      if (!finite)
        ++bad;
      if (!active || !finite)
        continue;
      for (unsigned int c = 0; c < 4; ++c)
        _rates[c * _n + k] = (new_vals[c] - _state[c * _n + k]) / dt;
    }
#endif
  }
  _communicator.broadcast(_rates);
  _communicator.broadcast(bad);
  if (bad)
    mooseWarning("IncrementalSurrogateUO: ", bad, " cells returned non-finite values; their rates are 0");
  _ready = true;
}

Real
IncrementalSurrogateUO::rate(const Elem * elem, unsigned int c) const
{
  if (!_ready)
    return 0.0;
  return _rates[c * _n + gridIndex(elem)];
}
