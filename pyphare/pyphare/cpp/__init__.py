import importlib
import json
import os

_libs = {}


def _mhd_ghost_width(reconstruction):
    """The MHD field ghost width a reconstruction needs, see MHDOpts::field_ghost_width."""
    return 2 if reconstruction == "Constant" else 4


def _simulator_id_parts(sim):
    """The module identity: what the data layout depends on, see SimOpts.
    The MHD solver and the refined particle count are chosen at run time among those built in
    the module."""
    parts = [str(sim.ndim)]

    if sim.interp_order:  # the refined particle count is chosen at run time
        parts += [str(sim.interp_order)]

    if sim.mhd_timestepper:
        parts += [f"mhd{_mhd_ghost_width(sim.reconstruction)}"]

    return parts


def _permutation_line_parts(sim):
    """The res/sim permutation file fields, in the order the res/sim files list them."""
    parts = [str(sim.ndim)]

    if sim.interp_order:
        parts += [str(sim.interp_order), str(sim.refined_particle_nbr)]

    if sim.mhd_timestepper:
        hall_active = "true" if sim.hall else "false"
        parts += [
            sim.reconstruction,
            sim.limiter,
            sim.riemann,
            hall_active,
        ]

    return parts


def simulator_id(sim):
    return "_".join(_simulator_id_parts(sim))


def permutation_line(sim):
    """The res/sim permutation file line that builds this simulation's module and solver.
    Not derivable from simulator_id: the MHD solver is not part of the module identity."""
    return ",".join(_permutation_line_parts(sim))


def built_simulator_ids():
    """Permutations present in the loaded build, or None if pybindlibs itself is
    not importable (no build on PYTHONPATH at all)."""
    import pkgutil

    try:
        import pybindlibs
    except ModuleNotFoundError:
        return None

    return sorted(
        name[len("cpp_") :]
        for _, name, _ in pkgutil.iter_modules(pybindlibs.__path__)
        if name.startswith("cpp_") and name != "cpp_etc"
    )


def _no_such_module_message(sim, mod_str):
    built = built_simulator_ids()
    if built is None:
        listing = "    pybindlibs not importable -- no build on PYTHONPATH"
    elif built:
        listing = "\n".join(f"    {name}" for name in built)
    else:
        listing = "    (none)"
    return (
        f"No module named '{mod_str}'.\n"
        f"This run needs the build permutation\n"
        f"    {permutation_line(sim)}\n"
        f"Add it to a res/sim permutation file (res/sim/all.txt) and rebuild.\n"
        f"Permutations currently built:\n{listing}"
    )


def cpp_lib(sim):
    global _libs

    mod_str = f"pybindlibs.cpp_{simulator_id(sim)}"
    if mod_str not in _libs:
        try:
            _libs[mod_str] = importlib.import_module(mod_str)
        except ModuleNotFoundError as e:
            raise ModuleNotFoundError(_no_such_module_message(sim, mod_str)) from e
    return _libs[mod_str]


def cpp_etc_lib():
    return importlib.import_module("pybindlibs.cpp_etc")


def build_config():
    return cpp_etc_lib().phare_build_config()


def build_config_as_json():
    return json.dumps(build_config())


def split_pyarrays_fn(sim):
    """the refined particle count is chosen at run time, a module holds every implemented one"""
    split = cpp_lib(sim).split_pyarray_particles
    return lambda particles: split(particles, sim.refined_particle_nbr)


def mpi_rank():
    return cpp_etc_lib().mpi_rank()


def mpi_size():
    return cpp_etc_lib().mpi_size()


def mpi_barrier():
    return cpp_etc_lib().mpi_barrier()


def mpi_abort(code=1):
    """ends every rank, for errors where the other ranks may be blocked waiting on this one"""
    return cpp_etc_lib().mpi_abort(code)


def mpi_initialized():
    return cpp_etc_lib().mpi_initialized()


def mpi_hostname():
    return cpp_etc_lib().mpi_hostname()


def mpi_is_root_rank_for_host():
    """collective on first call, every rank must make the first call"""
    return cpp_etc_lib().mpi_is_root_rank_for_host()


def is_rank0():
    """works before MPI is initialized, or without the C++ module, falling back to rank 0"""
    try:
        if mpi_initialized():
            return mpi_rank() == 0
    except ImportError:
        # missing module or mpi not initialized
        ...
    # Open MPI, PMIx, MPICH/Intel MPI (hydra), slurm srun
    envs = ["OMPI_COMM_WORLD_RANK", "PMIX_RANK", "PMI_RANK", "SLURM_PROCID"]
    for env in envs:
        if env in os.environ:
            return int(os.environ[env]) == 0
    return True  # FALL BACK ALWAYS RANK 0


def print_rank0(*args, **kwargs):
    if is_rank0():
        print(*args, **kwargs)
