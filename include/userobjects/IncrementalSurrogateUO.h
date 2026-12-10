#pragma once

#include "ElementUserObject.h"

#include <memory>
#include <unordered_map>

#ifdef MOOSE_LIBTORCH_ENABLED
#include "TorchScriptModule.h"
#endif

/**
 * Advances the cell-averaged temperature and species (Y1, Y2, Y3) of a structured QUAD4 mesh by
 * one time step with the incremental kinetics surrogate (TorchScript export of
 * 1D_reactive_model/ml/export_torchscript.py), which replaces conduction and reaction.
 *
 * Every time step (execute_on = TIMESTEP_BEGIN) it
 *   1. gathers the old (start of step) element values of T, Y1, Y2, Y3 onto an nx x ny grid,
 *      ordered by element centroid on the reference mesh (MPI sum, every rank has the grid),
 *   2. runs the network once on rank 0 for the step dt (sub-stepping is inside the module),
 *   3. broadcasts the result and stores per element the rates (U_new - U_old) / dt.
 *
 * IncrementalSurrogateMaterial exposes the rates as material properties; ADMatBodyForce kernels
 * add them to the T and Y equations next to their time derivatives, so with the other (mechanical)
 * sources the update is U_new = U_old + dt * (surrogate rate + FE sources): Lie splitting with the
 * surrogate evaluated on the start-of-step state.
 *
 * Model interface: input (1, 7, nx, ny) float64 = Y1, Y2, Y3, T, dt [ns], hx [nm], hy [nm];
 * output (1, 4, nx, ny) float64 = Y1, Y2, Y3, T at t + dt. Mesh lengths and times are converted
 * with length_scale (nm per mesh length unit) and time_scale (ns per time unit).
 *
 * Version-3 models (density input, exported with has_rho = true) take one more channel, the
 * relative density rho / reference_density, before dt:
 *   input (1, 8, nx, ny) float64 = Y1, Y2, Y3, T, rho_rel, dt, hx, hy.
 * The channel count is read from the model file; a version-3 model needs the density variable and
 * an older model refuses it. rho_rel is clamped to relative_density_bounds (the trained range).
 */
class IncrementalSurrogateUO : public ElementUserObject
{
public:
  static InputParameters validParams();

  IncrementalSurrogateUO(const InputParameters & parameters);

  virtual void initialSetup() override;
  virtual void initialize() override;
  virtual void execute() override;
  virtual void threadJoin(const UserObject & y) override;
  virtual void finalize() override;

  /// Rate of component c (0 = T, 1 = Y1, 2 = Y2, 3 = Y3) in element elem, per time unit
  Real rate(const Elem * elem, unsigned int c) const;

  /// True once a step has been evaluated
  bool ready() const { return _ready; }

protected:
  /// Grid index (i * ny + j) of an element on the reference mesh
  unsigned int gridIndex(const Elem * elem) const;
  void buildIndex();

  const unsigned int _nx;
  const unsigned int _ny;
  const unsigned int _n;
  const Real _length_scale;
  const Real _time_scale;
  const unsigned int _num_threads;
  const Real _mask_threshold;
  const bool _clamp_species;
  const Real _reference_density;
  const Real _rho_min;
  const Real _rho_max;

  /// Old (start of step) values of the coupled fields
  const VariableValue & _T_old;
  const VariableValue & _Y1_old;
  const VariableValue & _Y2_old;
  const VariableValue & _Y3_old;
  const VariableValue * const _mask;
  const VariableValue * const _inactive;
  const Real _inactive_threshold;
  /// Optional density (any units; divided by reference_density)
  const VariableValue * const _density;
  /// True if the model takes the density channel (version 3)
  bool _model_density;
  /// Clamped-density warning already printed
  bool _warned_density;

  Real _xmin, _ymin, _hx, _hy;
  std::unordered_map<dof_id_type, unsigned int> _index;

  /// Gathered state: channels T, Y1, Y2, Y3, active (1/0), filled, relative density, each _n long
  std::vector<Real> _state;
  /// Rates per grid cell: channels T, Y1, Y2, Y3, each _n long
  std::vector<Real> _rates;
  bool _ready;

#ifdef MOOSE_LIBTORCH_ENABLED
  std::shared_ptr<Moose::TorchScriptModule> _model;
#endif
};
