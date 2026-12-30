project('yaeos', 'c',
  version : '3.1.0',
  license: 'MPL',
  meson_version: '>=0.64.0',
  default_options : ['warning_level=2'],
)

if get_option('debug')
  message('COMPILING DEBUGABLE VERSION')
else
  message('COMPILING OPTIMIZED VERSION')
endif

add_languages('fortran', native: false)

fc = meson.get_compiler('fortran')
fc_version = fc.version()

meson_path = meson.current_build_dir()

# Check if we are on Windows
is_windows = host_machine.system() == 'windows'
is_macos = host_machine.system() == 'darwin'

# On Windows OpenMP is linked explicitly through '-lgomp' below, so OpenMP
# detection is only required where the dependency is actually used.
omp = dependency('openmp', required : not is_windows)

# lapack = dependency('lapack')

py_mod = import('python')
py = py_mod.find_installation(pure: false)
py_dep = py.dependency()

incdir_numpy = run_command(py,
  ['-c', 'import os; os.chdir(".."); import numpy; print(numpy.get_include())'],
  check : true
).stdout().strip()


incdir_f2py = run_command(py,
    ['-c', 'import os; os.chdir(".."); import numpy.f2py; print(numpy.f2py.get_include())'],
    check : true
).stdout().strip()


# fpm
# fflags = '-g -fPIC -funroll-loops -fstack-arrays -Ofast -frepack-arrays -faggressive-function-elimination -fopenmp'
# if get_option('debug')
#   fflags = '-g -fPIC -Og'
# else
#   fflags = '-g -fPIC -funroll-loops -fstack-arrays -Ofast -frepack-arrays -faggressive-function-elimination -fopenmp'
# endif

# The library needs OpenMP too, not only the extension: `flash_grid` calls it
# from several threads, and without the flag the `threadprivate` directives
# (Fortran) and pragmas (C) are ignored.
fflags = '-g -fno-tree-vrp -fPIC -O2 -fopenmp'
cflags = '-g -fno-tree-vrp -fPIC -fopenmp'
fpm_build_dir = meson_path / 'fpm_build'

## GLIBC patches
# from glibc >= 2.41 executable stack is not an option, so we force heap
# allocation
cc = meson.get_compiler('c')
# quadmath is linked manually on Windows (-lquadmath below).
quadmath_dep = cc.find_library('quadmath', required : not is_windows)

if not is_windows
  # Flags needed after glibc 2.41. Only available from gcc 14.1
  if fc_version.version_compare('>=14.1')
    message('Fortran compiler version is 14.1 or newer.')
  else
    error('Fortran compiler version 14.1 or newer is required!')
  endif

  # Local arrays on the stack: avoids a malloc/free per array in every
  # model evaluation (~20 % faster). The O(nc^3) work arrays are allocatable,
  # so they stay on the heap. Not on Windows, where the default stack is 1 MB.
  fflags = fflags + ' -fstack-arrays'
  fflags = fflags + ' -ftrampoline-impl=heap -fno-tree-slp-vectorize -fno-aggressive-loop-optimizations -ffree-line-length-none -fno-strict-aliasing -fno-common -fno-inline-small-functions'
  cflags = cflags + ' -ftrampoline-impl=heap -fno-tree-slp-vectorize -fno-aggressive-loop-optimizations -ffree-line-length-none -fno-strict-aliasing -fno-common -fno-inline-small-functions'
  fpm = run_command(
      'fpm',
      'install',
      '--profile',
      'release',
      '--verbose',
      '--flag',
      fflags,
      '--c-flag',
      cflags,
      '--link-flag',
      '-static-libgcc',
      '--prefix',
      fpm_build_dir,
      check : false
  )
else
  fflags = fflags + ' -static'
  cflags = cflags + ' -static'
  fpm = run_command(
      'fpm',
      'install',
      '--profile',
      'release',
      '--verbose',
      '--flag',
      fflags,
      '--c-flag',
      cflags,
      '--prefix',
      fpm_build_dir,
      check : false
  )
endif


# Error printing
message('fpm build output:')
output = fpm.stdout().strip()
message(output)
err = fpm.stderr().strip()
if fpm.returncode() != 0
  error('fpm install failed with exit code ' + fpm.returncode().to_string() + ':\n' + err)
endif
message('fpm build error:')
message(err)

# f2py
source_path = meson.global_source_root() / '..' / 'c_interface' / 'yaeos_c.f90'
c_wrapper = files(source_path)
module_name = 'yaeos_python'

f2py_gen_source = custom_target(module_name + '.c',
  input: c_wrapper,
  output: [module_name + 'module.c', module_name + '-f2pywrappers2.f90'],
  command: [
    py,
    '-m',
    'numpy.f2py',
    '@INPUT@',
    '-m',
    module_name,
    '--lower'
  ]
)

# =============================================================================
# Install Python sources
# -----------------------------------------------------------------------------
# yaeos root
python_lib = 'yaeos'
python_sources = [
    python_lib / '__init__.py',
    python_lib / 'core.py',
    python_lib / 'constants.py',
    python_lib / 'envelopes.py',
    python_lib / 'flash_status.py',
    python_lib / 'gpec.py',
]
py.install_sources(python_sources, subdir:python_lib)


## lib
fapi_sources = [python_lib / 'lib' / '__init__.py']
py.install_sources(fapi_sources, subdir:python_lib / 'lib')


## models
models_sources = [python_lib / 'models' / '__init__.py']
py.install_sources(models_sources, subdir:python_lib / 'models')

## groups
groups_sources = [python_lib / 'models' / 'groups.py']
py.install_sources(groups_sources, subdir:python_lib / 'models')

### models.excess_gibbs
excess_gibbs_sources = [
  python_lib / 'models' / 'excess_gibbs' / '__init__.py',
  python_lib / 'models' / 'excess_gibbs' / 'nrtl.py',
  python_lib / 'models' / 'excess_gibbs' / 'unifac.py',
  python_lib / 'models' / 'excess_gibbs' / 'psrk_unifac.py',
  python_lib / 'models' / 'excess_gibbs' / 'dortmund.py',
  python_lib / 'models' / 'excess_gibbs' / 'uniquac.py',
]
py.install_sources(excess_gibbs_sources, subdir:python_lib / 'models' / 'excess_gibbs')


### models.residual_helmholtz
residual_helmholtz_sources = [
  python_lib / 'models' / 'residual_helmholtz' / '__init__.py',
  python_lib / 'models' / 'residual_helmholtz' / 'volume_translation.py',
]
py.install_sources(residual_helmholtz_sources, subdir:python_lib / 'models' / 'residual_helmholtz')

#### models.residual_helmholtz.cubic_eos
cubic_eos_sources = [
  python_lib / 'models' / 'residual_helmholtz' / 'cubic_eos' / '__init__.py',
  python_lib / 'models' / 'residual_helmholtz' / 'cubic_eos' / 'cubic_eos.py',
  python_lib / 'models' / 'residual_helmholtz' / 'cubic_eos' / 'alphas.py',
  python_lib / 'models' / 'residual_helmholtz' / 'cubic_eos' / 'mixing_rules.py'
]
py.install_sources(cubic_eos_sources, subdir:python_lib / 'models' / 'residual_helmholtz' / 'cubic_eos')

#### models.residual_helmholtz.saft
saft_sources = [
  python_lib / 'models' / 'residual_helmholtz' / 'saft' / '__init__.py',
  python_lib / 'models' / 'residual_helmholtz' / 'saft' / 'pcsaft.py',
]
py.install_sources(saft_sources, subdir:python_lib / 'models' / 'residual_helmholtz' / 'saft')

#### models.residual_helmholtz.multifluid
cubic_eos_sources = [
  python_lib / 'models' / 'residual_helmholtz' / 'multifluid' / '__init__.py',
  python_lib / 'models' / 'residual_helmholtz' / 'multifluid' / 'gerg2008.py',
]
py.install_sources(cubic_eos_sources, subdir:python_lib / 'models' / 'residual_helmholtz' / 'multifluid')

#### fitting
fitting = [
  python_lib / 'fitting' / '__init__.py',
  python_lib / 'fitting' / 'core.py',
  python_lib / 'fitting' / 'model_setters.py',
  python_lib / 'fitting' / 'solvers.py'
]
py.install_sources(fitting, subdir:python_lib / 'fitting')

#### tools
tools = [
  python_lib / 'tools' / '__init__.py',
  python_lib / 'tools' / 'writers.py',
]
py.install_sources(tools, subdir:python_lib / 'tools')

# =============================================================================
# Extension fortran module
# -----------------------------------------------------------------------------
inc_np = include_directories(incdir_numpy, incdir_f2py, 'fpm_build' / 'include')

# Prepare link arguments based on OS
extra_link_args = ['-L' + fpm_build_dir / 'lib', '-l' + 'yaeos']

if is_windows
  # For Windows: Force static linking for math, fortran, AND openmp runtimes
  extra_link_args += [
    '-static-libgcc',
    '-static-libgfortran',
    '-Wl,-Bstatic',
    '-llapack',
    '-lblas',
    '-lquadmath',
    '-lgomp',
    '-Wl,-Bdynamic'
  ]
  ext_dependencies = [py_dep]
elif is_macos
  # Use the system Accelerate framework for BLAS/LAPACK on both macOS
  # architectures instead of relying on Homebrew-provided libraries.
  extra_link_args += [
    '-framework',
    'Accelerate',
    '-lgfortran',
    '-lquadmath',
    '-fopenmp',
    '-static-libgcc'
  ]
  ext_dependencies = [py_dep, omp, quadmath_dep]
else
  # For Linux: Standard dynamic linking
  extra_link_args += ['-llapack', '-lblas', '-lgfortran', '-lquadmath', '-fopenmp', '-static-libgcc']
  ext_dependencies = [py_dep, omp, quadmath_dep]
endif

py.extension_module(module_name,
  [c_wrapper, f2py_gen_source],
  incdir_f2py / 'fortranobject.c',
  include_directories: [inc_np],
  dependencies : ext_dependencies, # Use the conditional list
  link_args: extra_link_args,
  subdir: python_lib / 'lib',
  install: true,
  c_args: ['-g', '-Og'],
)
#LDFLAGS=-Wl,-rpath=.,-z,noexecstack
