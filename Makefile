#=======================================================================
#                       compiler names and flags
#=======================================================================
USE_CUDA = 1
USE_CVODE = 0
USE_MICROMAG = 1
USE_MATLAB = 0
MATLAB_INCLUDE ?=
USE_CDFMM ?= 0

# /usr/local/MATLAB/<version>/extern/include (Linux)
# "C:\Program Files\MATLAB\<version>\extern\include" (Win)
CPP = icx
FC = ifx
MKFILE_PATH := $(shell dirname $(realpath $(firstword $(MAKEFILE_LIST))))
# The CI job unpacks the sundials artifact into <repo>/cvode, so that is the
# default. A local sundials install lives somewhere else, so allow both the
# environment and the command line to override it, e.g.
#   make ... USE_CVODE=1 CVODE_ROOT="C:/Program Files (x86)/sundials-7.2.1"
CVODE_ROOT ?= ${MKFILE_PATH}/cvode

# dip-fmm is a shared C ABI library. Its native Fortran convenience module is
# compiled again by MagTense with the same compiler and flags as the solver.
# The checkout is dip-fmm/ inside the MagTense repository when there is one,
# otherwise dip-fmm/ next to the repository, which is also where the Visual
# Studio project and buildMagTenseMEX look by default.
CDFMM_DIR ?= $(if $(wildcard dip-fmm/CMakeLists.txt),dip-fmm,../dip-fmm)
CDFMM_ROOT ?= $(abspath $(CDFMM_DIR)/local)
CDFMM_BUILD_DIR ?= $(abspath $(CDFMM_DIR)/build-release)
# dip-fmm's CUDA sources are written against the CUDA 13.3 toolchain that
# python/.build/env-*-linux.yml installs; nvcc 12.x does not compile them.
# sm_120 is the consumer Blackwell generation (RTX 50 series) and needs
# nvcc >= 12.8. Pass CDFMM_CUDA_ARCHITECTURES=native for a quicker build
# that only targets the GPU in the build machine.
CDFMM_CUDA_ARCHITECTURES ?= 75;80;86;89;90;120
# dip-fmm's CUDA backend follows USE_CUDA. It is selected at run time, so a
# dip-fmm built with it also serves a MagTense built with USE_CUDA=0; the two
# MATLAB solver MEX files (CUDA and NoCUDA) share one dip-fmm that way, with
# CDFMM_ENABLE_CUDA=ON given to the USE_CUDA=0 library build.
CDFMM_ENABLE_CUDA ?= $(if $(filter 1,${USE_CUDA}),ON,OFF)
# Highest expansion order dip-fmm compiles its procedural point kernels for
# (1-20). Orders above this fall back to precomputed operators.
CDFMM_PROCEDURAL_MAX_ORDER ?= 10
# Toolchain used for the dip-fmm build. The defaults are the conda
# environment's compilers so that dip-fmm, the MagTense CUDA kernels and the
# Python extension all link against the same CUDA runtime and C++ library.
# dip-fmm's internal OpenMP (CDFMM_OPENMP=1, the default when the environment
# has Intel's libiomp5). MagTense runs on Intel's OpenMP runtime (ifx, MKL
# intel_thread), so dip-fmm is compiled with -fopenmp but linked against that
# same libiomp5 (which implements GCC's GOMP_* entry points) instead of libgomp:
# one runtime per process, never libgomp next to libiomp5. Plan construction
# (serial set-up) then uses all threads, which matters for tetrahedra (no exact
# pair reuse: 100 nm ellipsoid, 11.7k elements, depth 4: 96 s on 8 cores instead
# of tens of minutes on one); CPU evaluation in the minimizer also ran 2-3x
# faster on 8 cores with identical energies. Nested regions stay serial
# (OMP_MAX_ACTIVE_LEVELS=1). CDFMM_OPENMP=0 restores the previous single-threaded
# dip-fmm.
#
# On Windows the C++ compiler is the environment's icx: it has the MSVC ABI, so
# its objects link with the CUDA ones (nvcc there uses cl from the developer
# shell as its host compiler), and its OpenMP runtime is libiomp5md, the one
# ifx and MKL intel_thread already bring into the process. Nothing has to be
# redirected, so CDFMM_OPENMP defaults to 1.
#
# CDFMM_MKL_LINK: how dip-fmm links oneMKL. "dynamic" shares the environment's
# MKL with the Python extension. A MATLAB build (USE_MATLAB=1) needs "static",
# i.e. MKL inside the dip-fmm library itself, as the MEX files do it:
#  - Linux: MATLAB has its own MKL with 64-bit integers in the process, and a
#    dynamically linked sgemm of dip-fmm (32-bit integers) binds to that one.
#    Nothing crashes: oneMKL prints "Parameter 8 was incorrect on entry to
#    SGEMM" for every call and the far field is silently missing (a 20 % error
#    on the CPU, whatever the expansion order). The library is therefore also
#    linked with --exclude-libs,ALL, which keeps the MKL symbols out of its
#    dynamic symbol table so that its own calls cannot be bound elsewhere.
#  - Windows: MATLAB is not started from the conda environment, so
#    mkl_intel_thread.2.dll and friends are not on its PATH.
CDFMM_MKL_LINK ?= $(if $(filter 1,${USE_MATLAB}),static,dynamic)
comma := ,
ifeq ($(OS),Windows_NT)
CDFMM_OPENMP ?= 1
CDFMM_C_COMPILER ?= $(subst \,/,${CONDA_PREFIX})/Library/bin/icx.exe
CDFMM_CXX_COMPILER ?= $(CDFMM_C_COMPILER)
CDFMM_CUDA_COMPILER ?= $(subst \,/,${CONDA_PREFIX})/Library/bin/nvcc.exe
else
CDFMM_IOMP5 ?= ${CONDA_PREFIX}/lib/libiomp5.so
CDFMM_OPENMP ?= $(if $(wildcard ${CDFMM_IOMP5}),1,0)
CDFMM_C_COMPILER ?= $(if $(wildcard ${CONDA_PREFIX}/bin/x86_64-conda-linux-gnu-gcc),${CONDA_PREFIX}/bin/x86_64-conda-linux-gnu-gcc,gcc)
CDFMM_CXX_COMPILER ?= $(if $(wildcard ${CONDA_PREFIX}/bin/x86_64-conda-linux-gnu-g++),${CONDA_PREFIX}/bin/x86_64-conda-linux-gnu-g++,g++)
CDFMM_CUDA_COMPILER ?= $(if $(wildcard ${CONDA_PREFIX}/bin/nvcc),${CONDA_PREFIX}/bin/nvcc,nvcc)
# MATLAB loads its own libstdc++ before any other (R2024b: up to
# GLIBCXX_3.4.30), and a libcdfmm_c.so compiled by the environment's g++ 13
# does not load against it: "version `GLIBCXX_3.4.31' not found", reported as
# an invalid MEX file. The interface of the library is plain C, so for a MATLAB
# build (USE_MATLAB=1) the C++ runtime is linked into it statically.
CDFMM_SHARED_LINKER_FLAGS ?= $(if $(filter 1,${USE_MATLAB}),-static-libstdc++ -static-libgcc -Wl$(comma)--exclude-libs$(comma)ALL,)
endif
CUDA_HOST_COMPILER ?= ${CONDA_PREFIX}/bin/x86_64-conda-linux-gnu-g++

#=======================================================================
#                    Recursive make on Windows
#
# Recipes are run through conda's msys sh, which mounts ${CONDA_PREFIX}/Library
# as / and binds /bin to Library/usr/bin. The PATH entry Library/bin - the only
# directory holding make.exe - is therefore translated to /bin, where it is
# shadowed, and a recursive make invoked by name fails with
#   /usr/bin/sh: line 1: make: command not found
# Pinning MAKE to the absolute path of the conda make.exe makes every sub-make
# resolve, no matter how the top-level make was invoked.
#=======================================================================
ifeq ($(OS),Windows_NT)
	CONDA_MAKE := $(wildcard $(subst \,/,${CONDA_PREFIX})/Library/bin/make.exe)
	ifneq ($(CONDA_MAKE),)
		MAKE := $(CONDA_MAKE)
	endif

	# The include paths are passed to the compiler unquoted, and they have to
	# stay that way: a quote is what makes make hand the recipe to msys sh
	# instead of exec'ing it, and that shell rewrites every /-leading argument
	# of a native program into a path, so /O3, /fpp and the /D defines silently
	# turn into C:/.../Library/O3 and friends and the build comes out wrong.
	# Unquoted, a path with a space is split into two arguments instead, so the
	# space is taken out of the path rather than quoted around, by asking for
	# the 8.3 short form. CI passes paths that have no spaces and never gets here.
	SPACE :=
	SPACE := $(SPACE) $(SPACE)
	short_path = $(if $(findstring $(SPACE),$1),$(or $(shell cygpath -d -m "$1"),$1),$1)
	ifneq ($(MATLAB_INCLUDE),)
		override MATLAB_INCLUDE := $(call short_path,$(MATLAB_INCLUDE))
	endif
	override CVODE_ROOT := $(call short_path,$(CVODE_ROOT))
	# cdfmm_fortran.f90 is compiled straight out of CDFMM_ROOT by such a recipe.
	override CDFMM_ROOT := $(call short_path,$(CDFMM_ROOT))
endif

#=======================================================================
#                    Optional FMM library
#=======================================================================
# The FMM3D backend (external/FMM3D, USE_FMM3D) has been removed; dip-fmm
# (USE_CDFMM=1) is the FMM demag backend. Fail loudly rather than silently
# building without FMM when an old command line still asks for it.
ifeq ($(USE_FMM3D),1)
$(error USE_FMM3D=1: the FMM3D backend has been removed. Use USE_CDFMM=1 for the dip-fmm backend)
endif

# Make high-level targets depend on the optional FMM library only when enabled.
ALL_DEPS :=
PY_DEPS :=
ifeq ($(USE_CDFMM),1)
ALL_DEPS += cdfmm
PY_DEPS  += cdfmm
endif
#=======================================================================

ifeq (${UNAME}, Darwin)
	FC = gfortran
	USE_CUDA = 0
	USE_MKL = 0
	USE_MICROMAG = 0
	USE_MATLAB = 0
endif

ifeq (${FC}, ifx)
	ifeq ($(OS),Windows_NT)
		# /heap-arrays and /traceback match the Linux flags below. Without /heap-arrays
		# ifx puts array temporaries on the stack, and create_CSR_matrix builds three of
		# them at once - pack(rows), pack(columns), pack(values) - sized by the length of
		# the interpolation stencil list. That list grows as ~51x the number of tiles, so
		# from roughly 15000 tiles the three temporaries exceed the stack and the process
		# dies with STATUS_STACK_OVERFLOW (0xC00000FD) inside computeDifferentialOperators-
		# FromMesh_DirectLap. /traceback is what makes any such abort say where it happened.
		FFLAGS = /O3 /fpp /real-size:64 /Qopenmp /assume:nocc_omp /fpe:0 \
			/heap-arrays:1024 /traceback \
			/fp:source /nologo /DUSE_CVODE=${USE_CVODE} /DUSE_MATLAB=${USE_MATLAB} \
			/DUSE_CUDA=${USE_CUDA} /DUSE_MICROMAG=${USE_MICROMAG} \
			/DUSE_CDFMM=${USE_CDFMM}
	else
		FFLAGS = -O3 -fpp -real-size 64 -qopenmp -assume nocc_omp -fpe0 \
			-heap-arrays 1024 -traceback \
			-fp-model=source -fpic -nologo -DUSE_CVODE=${USE_CVODE} \
			-DUSE_MATLAB=${USE_MATLAB} -DUSE_CUDA=${USE_CUDA} \
			-DUSE_MICROMAG=${USE_MICROMAG} \
			-DUSE_CDFMM=${USE_CDFMM}

	endif
else ifeq (${FC}, gfortran)
	FFLAGS = -O3 -fdefault-real-8 -fopenmp -ffree-line-length-512 -cpp -fPIC \
		-DUSE_MICROMAG=0 -DUSE_CVODE=${USE_CVODE} \
		-DUSE_CDFMM=${USE_CDFMM}

endif

PYTHON_MODN = magtensesource
PYTHON_LIBPATH = python/src/magtense/lib

AUXMT_PATH = source/AuxMT
NUM_INT_PATH = source/NumericalIntegration
TILE_DEMAG_TENSOR_PATH = source/TileDemagTensor
DEMAG_FIELD_PATH = source/DemagField
MICROMAG_PATH = source/MagTenseMicroMag
FORTRAN_CUDA_PATH = source/MagTenseFortranCuda/cuda
STANDALONE_PATH = source/MagTense_StandAlone
FORCEINTEGRATOR_PATH = source/MagneticForceIntegrator

VPATH = ${AUXMT_PATH}:${NUM_INT_PATH}:${TILE_DEMAG_TENSOR_PATH}:${DEMAG_FIELD_PATH}:\
${MICROMAG_PATH}:${FORTRAN_CUDA_PATH}:${STANDALONE_PATH}:${FORCEINTEGRATOR_PATH}

ifeq ($(OS),Windows_NT)
	CONDA_PATH = $(subst \,/,${CONDA_PREFIX})
	# CUDA 13 moved the win-64 import libraries from Library/lib into the
	# Library/lib/x64 subdirectory that the standalone toolkit installer has
	# always used, and the conda activation script only extends INCLUDE, not
	# LIB - so nothing else puts that directory on the linker's search path and
	# the python link dies with "LNK1181: cannot open input file 'cublas.lib'".
	# Probe for it rather than pin it, so a CUDA 12 environment still works.
	CUDA_ROOT = $(if $(wildcard ${CONDA_PATH}/Library/lib/x64/cudart.lib),${CONDA_PATH}/Library/lib/x64,${CONDA_PATH}/Library/lib)
	MKL = -L${CONDA_PATH}/Library/lib -lmkl_intel_lp64_dll -lmkl_intel_thread_dll \
		-lmkl_core_dll -lmkl_blas95_lp64 -llibiomp5md
		
	AUXMT_PATH_ROOT     := $(abspath $(AUXMT_PATH))
	
	LDFLAGS = '/DEFAULTLIB:msvcrt.lib /NODEFAULTLIB:libcmt.lib /LIBPATH:${CONDA_PATH}/Library/lib'
	
	LIB_SUFFIX = .lib
	PY_MOD_SUFFIX = .pyd
	CVODE_SUFFIX = _static

	ifeq (${FC}, ifx)
		EXTRA_FFLAGS = "${FFLAGS} /assume:underscore /names:lowercase"
		OPT = ${CONDA_PATH}/Library/include \
			-I${CONDA_PATH}/Library/include/intel64/lp64 \
			-I${CONDA_PATH}/opt/compiler/include/intel64
		LIB_OPT = -llibDemagField -llibTileDemagTensor -llibNumericalIntegration
	endif
else
 	MKL = -L${CONDA_PREFIX}/lib -lmkl_rt -liomp5 -lmkl_blas95_lp64 -lpthread -lm -ldl
	CUDA_ROOT = ${CONDA_PREFIX}/lib
# adding LD flags here to aviod "cannot enable executable stack as shared object requires" on newer Linux distributions.
	LDFLAGS = "-Wl,-z,noexecstack"
#	LDFLAGS += '-lstdc++ -liomp5'
	LIB_SUFFIX = .a
	PY_MOD_SUFFIX = .so
	CVODE_SUFFIX =

	ifeq (${FC}, ifx)
		EXTRA_FFLAGS = "${FFLAGS}"
		OPT = ${CONDA_PREFIX}/include -I${CONDA_PREFIX}/include/intel64/lp64
		LIB_OPT = -lNumericalIntegration -lTileDemagTensor -lDemagField
	endif
endif

ifeq (${FC}, gfortran)
	LIB_OPT =
endif

ifeq ($(USE_MKL),0)
	MKL =
endif


AUXMT = auxmt
ifeq ($(OS),Windows_NT)
	LIB_OPT += -llibAuxMT
else
	LIB_OPT += -lAuxMT
endif

ifeq ($(USE_MICROMAG),0)
	MICROMAG =
	ifeq ($(OS),Windows_NT)
		CP_LIB = cp ${DEMAG_FIELD_PATH}/libDemagField${LIB_SUFFIX} .
	else
		CP_LIB = cp ${AUXMT_PATH}/libAuxMT${LIB_SUFFIX} .
		CP_LIB += && cp ${NUM_INT_PATH}/libNumericalIntegration${LIB_SUFFIX} .
		CP_LIB += && cp ${TILE_DEMAG_TENSOR_PATH}/libTileDemagTensor${LIB_SUFFIX} .
		CP_LIB += && cp ${DEMAG_FIELD_PATH}/libDemagField${LIB_SUFFIX} .
	endif
else
	MICROMAG = micromagnetism
	ifeq ($(OS),Windows_NT)
		LIB_OPT = -llibAuxMT
		CP_LIB = cp ${AUXMT_PATH}/libAuxMT${LIB_SUFFIX} .
		
		LIB_OPT += -llibMagTenseMicroMag
		#CP_LIB = cp ${MICROMAG_PATH}/libMagTenseMicroMag${LIB_SUFFIX} .
		CP_LIB += && cp ${MICROMAG_PATH}/libMagTenseMicroMag${LIB_SUFFIX} .
		
	else
		LIB_OPT += -lMagTenseMicroMag
		CP_LIB = cp ${AUXMT_PATH}/libAuxMT${LIB_SUFFIX} .
		CP_LIB += && cp ${NUM_INT_PATH}/libNumericalIntegration${LIB_SUFFIX} .
		CP_LIB += && cp ${TILE_DEMAG_TENSOR_PATH}/libTileDemagTensor${LIB_SUFFIX} .
		CP_LIB += && cp ${DEMAG_FIELD_PATH}/libDemagField${LIB_SUFFIX} .
		CP_LIB += && cp ${MICROMAG_PATH}/libMagTenseMicroMag${LIB_SUFFIX} .
	endif



endif
#===================== dip-fmm Integration ==========================
ifeq ($(USE_CDFMM),0)
  CDFMM =
else
  ifeq ($(OS),Windows_NT)
    CDFMM = -L"${CDFMM_ROOT}/lib" -lcdfmm_c
    # Windows has no rpath: the extension finds cdfmm_c.dll because it sits in
    # the same directory, which is searched for an extension's dependencies.
    CP_CDFMM_DLL = cp "${CDFMM_ROOT}/bin/cdfmm_c.dll" ${PYTHON_LIBPATH}/
  else
    CDFMM = -L${CDFMM_ROOT}/lib -lcdfmm_c
    LDFLAGS = "-Wl,-z,noexecstack -Wl,-rpath,${CDFMM_ROOT}/lib"
  endif
endif
#===================================================================



ifeq ($(USE_MATLAB),0)
	FORCEINTEGRATOR =
else
	FORCEINTEGRATOR = forceintegrator
	CP_LIB += && cp ${FORCEINTEGRATOR_PATH}/libMagneticForceIntegrator${LIB_SUFFIX} .
endif

ifeq ($(USE_CUDA),0)
	COMPILE_CUDA =
	CUDA =
else
	COMPILE_CUDA = cuda
	CUDA = -L${CUDA_ROOT} -lcublas -lcudart -lcusparse -lcufft
	CP_LIB += && cp ${FORTRAN_CUDA_PATH}/libCuda${LIB_SUFFIX} .
	ifeq ($(OS),Windows_NT)
		CUDA += -lcuda
		LIB_OPT += -llibCuda
	else
		LIB_OPT += -lCuda
	endif
endif

ifeq ($(USE_CVODE),0)
	CVODE =
else
	CVODE = -L${CVODE_ROOT}/lib -lsundials_core${CVODE_SUFFIX} -lsundials_cvode${CVODE_SUFFIX} \
		-lsundials_fcore_mod -lsundials_fcvode_mod${CVODE_SUFFIX} -lsundials_fnvecserial_mod${CVODE_SUFFIX} \
		-lsundials_fsunmatrixdense_mod${CVODE_SUFFIX} -lsundials_fsunlinsolspgmr_mod${CVODE_SUFFIX}
endif

INCLUDE_OBJ = ${MKFILE_PATH}/${AUXMT_PATH} \
	-I${MKFILE_PATH}/${NUM_INT_PATH} \
	-I${MKFILE_PATH}/${TILE_DEMAG_TENSOR_PATH} \
	-I${MKFILE_PATH}/${DEMAG_FIELD_PATH} \
	-I${MKFILE_PATH}/${MICROMAG_PATH} \
	-I${MKFILE_PATH}/${FORTRAN_CUDA_PATH} 

PYTHON_MODN_ALL = _${PYTHON_MODN}${PY_MOD_SUFFIX}

#=======================================================================
#                    Build configuration consistency
#
# The USE_* settings are baked into the objects as preprocessor defines, so the
# static libraries and the python extension have to be built with the same set.
# Make cannot tell that a flag changed - the sources are unmodified, so nothing
# is recompiled - and a mismatch therefore surfaces only as a wall of unresolved
# symbols when the extension is linked. Building the libraries with USE_CDFMM=1
# and then linking with USE_CDFMM=0 leaves every dip-fmm symbol undefined, and
# the reverse leaves the dip-fmm adapter out of the extension.
#
# The settings are therefore recorded when the libraries are built and compared
# before the extension is linked, so that a mismatch is reported in terms of the
# flags that caused it.
#=======================================================================
BUILD_FLAGS_FILE := .build_flags
BUILD_FLAGS := USE_CUDA=${USE_CUDA} USE_CVODE=${USE_CVODE} USE_MATLAB=${USE_MATLAB} USE_MICROMAG=${USE_MICROMAG} USE_CDFMM=${USE_CDFMM}

# Written by the library targets once they have succeeded
RECORD_FLAGS = @echo "${BUILD_FLAGS}" > ${BUILD_FLAGS_FILE}

.PHONY: check-flags
check-flags:
	@if [ -f ${BUILD_FLAGS_FILE} ] && [ "`cat ${BUILD_FLAGS_FILE}`" != "${BUILD_FLAGS}" ]; then \
		echo "ERROR: the libraries and this link step were configured differently."; \
		echo "       libraries built with: `cat ${BUILD_FLAGS_FILE}`"; \
		echo "       linking with:         ${BUILD_FLAGS}"; \
		echo "       Re-run both steps with the same USE_* settings, or 'make clean' first."; \
		exit 1; \
	fi

#=======================================================================
#                    Optional dependency locations
#
# USE_CVODE=1 needs a sundials install and USE_MATLAB=1 needs MATLAB's extern
# headers, neither of which the repository carries. CI supplies both - it
# unpacks the sundials artifact into <repo>/cvode and passes MATLAB_INCLUDE on
# the command line - so a local build that leaves them unset is the only way to
# reach these paths, and the failures are unrecognisable without this check:
# a missing CVODE_ROOT surfaces as "error #7002" on every sundials module, and
# an empty MATLAB_INCLUDE expands to a bare -I that swallows the following -c,
# turning the compile into a link and burying the build under
# "libifcoremt.lib(for_main.obj) : error LNK2019: unresolved external MAIN__".
#=======================================================================
.PHONY: check-config
check-config:
ifeq ($(OS),Windows_NT)
	@case "${CVODE_ROOT}${MATLAB_INCLUDE}" in *" "*) \
		echo "ERROR: a dependency path still contains a space after 8.3 shortening."; \
		echo "       CVODE_ROOT     = ${CVODE_ROOT}"; \
		echo "       MATLAB_INCLUDE = ${MATLAB_INCLUDE}"; \
		echo "       The compiler is invoked without quotes - see the note at the top"; \
		echo "       of this Makefile - so the path is split on the space. Either move"; \
		echo "       the dependency somewhere without spaces, or enable 8.3 names on"; \
		echo "       the volume (fsutil 8dot3name set 0) and recreate the directory."; \
		exit 1;; \
	esac
endif
ifeq ($(USE_CVODE),1)
	@if [ ! -d "${CVODE_ROOT}/fortran" ]; then \
		echo "ERROR: USE_CVODE=1 but no sundials Fortran modules under CVODE_ROOT."; \
		echo "       CVODE_ROOT = ${CVODE_ROOT}"; \
		echo "       Point it at your sundials install, e.g."; \
		echo "         make ... USE_CVODE=1 CVODE_ROOT=\"C:/Program Files (x86)/sundials-7.2.1\""; \
		exit 1; \
	fi
endif
ifeq ($(USE_MATLAB),1)
	@if [ -z "${MATLAB_INCLUDE}" ]; then \
		echo "ERROR: USE_MATLAB=1 requires MATLAB_INCLUDE to be set."; \
		echo "       Point it at MATLAB's extern/include, e.g."; \
		echo "         make ... USE_MATLAB=1 MATLAB_INCLUDE=\"C:/Program Files/MATLAB/R2024b/extern/include\""; \
		exit 1; \
	fi
	@if [ ! -f "${MATLAB_INCLUDE}/fintrf.h" ]; then \
		echo "ERROR: no fintrf.h under MATLAB_INCLUDE."; \
		echo "       MATLAB_INCLUDE = ${MATLAB_INCLUDE}"; \
		exit 1; \
	fi
endif
#=======================================================================
#							Targets
#=======================================================================
.PHONY: all clean clean_cdfmm cdfmm

clean_cdfmm:
	@echo "Removing dip-fmm release build: ${CDFMM_BUILD_DIR}"
	cmake -E remove_directory "${CDFMM_BUILD_DIR}"
	@echo "Removing dip-fmm local installation: ${CDFMM_ROOT}"
	cmake -E remove_directory "${CDFMM_ROOT}"
	@echo "Preserved dip-fmm caches under $(abspath ${CDFMM_DIR})/caches"

cdfmm:
ifeq ($(USE_CDFMM),1)
ifeq ($(OS),Windows_NT)
	# Run from the same shell as the rest of the build: conda environment
	# activated, then vcvars64. dip-fmm's presets name g++, so the options are
	# spelled out instead. The environment is cleared of what the conda
	# activation scripts export for other purposes: CC/CXX=cl.exe and a Visual
	# Studio generator (vs2022), and a CUDA_PATH that points at the standalone
	# toolkit installed last rather than at the environment's own.
	# icx defaults to fast floating-point; -fp:precise gives the IEEE
	# semantics of the g++ build, which dip-fmm's double-double kernels need
	# (the dash spelling keeps msys from rewriting /fp:precise into a path).
	# MKLConfig.cmake sees icx and also wants oneMKL's SYCL libraries, which a
	# static link then requires although the environment has none; a value
	# outside its list (MKL_SYCL_LINK=none) is its way of leaving them out.
	@echo "dip-fmm OpenMP: CDFMM_OPENMP=${CDFMM_OPENMP}"
	cd "${CDFMM_DIR}" && CC= CXX= CMAKE_GENERATOR= CMAKE_GENERATOR_PLATFORM= CMAKE_GENERATOR_TOOLSET= \
		NVCC_PREPEND_FLAGS= CUDA_PATH="${CONDA_PATH}/Library" cmake -S . -G Ninja \
		-B "${CDFMM_BUILD_DIR}" \
		-DCMAKE_BUILD_TYPE=Release \
		-DCMAKE_INSTALL_PREFIX="${CDFMM_ROOT}" \
		-DCMAKE_C_COMPILER="${CDFMM_C_COMPILER}" \
		-DCMAKE_CXX_COMPILER="${CDFMM_CXX_COMPILER}" \
		-DCMAKE_CUDA_COMPILER="${CDFMM_CUDA_COMPILER}" \
		-DCMAKE_CUDA_ARCHITECTURES="${CDFMM_CUDA_ARCHITECTURES}" \
		-DCUDAToolkit_ROOT="${CONDA_PATH}/Library" \
		-DCDFMM_ENABLE_CUDA=${CDFMM_ENABLE_CUDA} \
		-DCDFMM_PROCEDURAL_MAX_ORDER="${CDFMM_PROCEDURAL_MAX_ORDER}" \
		-DCDFMM_EXTRA_COMPILE_OPTIONS=-fp:precise \
		-DCDFMM_ENABLE_MKL=ON \
		-DMKL_DIR="${CONDA_PATH}/Library/lib/cmake/mkl" \
		-DMKL_INTERFACE=lp64 \
		-DMKL_THREADING=intel_thread \
		-DMKL_LINK=${CDFMM_MKL_LINK} \
		-DMKL_SYCL_LINK=none \
		-DCDFMM_ENABLE_OPENMP=$(if $(filter 1,${CDFMM_OPENMP}),ON,OFF) \
		-DCDFMM_INSTALL_PYTHON_TO_ENV=OFF \
		-DCDFMM_BUILD_PYTHON=OFF \
		-DCDFMM_BUILD_FORTRAN_INTERFACE=OFF \
		-DCDFMM_BUILD_TESTS=OFF \
		-DCDFMM_BUILD_EXAMPLES=OFF \
		-DCDFMM_BUILD_BENCHMARKS=OFF
	cmake --build "${CDFMM_BUILD_DIR}" --parallel
	cmake --install "${CDFMM_BUILD_DIR}"
else
	@echo "dip-fmm OpenMP: CDFMM_OPENMP=${CDFMM_OPENMP}$(if $(filter 1,${CDFMM_OPENMP}), (linked to ${CDFMM_IOMP5}), (no libiomp5 at ${CDFMM_IOMP5}: single-threaded dip-fmm))"
	# CMAKE_INSTALL_LIBDIR=lib: on Red Hat-type systems (RHEL/Rocky/Alma, e.g. the
	# Niflheim cluster) GNUInstallDirs would install into lib64, but the link line,
	# the rpath and check-cdfmm all look in ${CDFMM_ROOT}/lib.
	cd "${CDFMM_DIR}" && CPATH= CPLUS_INCLUDE_PATH= cmake --preset release \
		-B "${CDFMM_BUILD_DIR}" \
		-DCMAKE_INSTALL_PREFIX="${CDFMM_ROOT}" \
		-DCMAKE_INSTALL_LIBDIR=lib \
		-DCMAKE_C_COMPILER="${CDFMM_C_COMPILER}" \
		-DCMAKE_CXX_COMPILER="${CDFMM_CXX_COMPILER}" \
		-DCMAKE_CUDA_COMPILER="${CDFMM_CUDA_COMPILER}" \
		-DCMAKE_CUDA_HOST_COMPILER="${CDFMM_CXX_COMPILER}" \
		-DCMAKE_CUDA_ARCHITECTURES="${CDFMM_CUDA_ARCHITECTURES}" \
		-DCDFMM_ENABLE_CUDA=${CDFMM_ENABLE_CUDA} \
		-DCDFMM_PROCEDURAL_MAX_ORDER="${CDFMM_PROCEDURAL_MAX_ORDER}" \
		-DCMAKE_SHARED_LINKER_FLAGS="${CDFMM_SHARED_LINKER_FLAGS}" \
		-DCDFMM_ENABLE_MKL=ON \
		-DMKL_DIR="${CONDA_PREFIX}/lib/cmake/mkl" \
		-DMKL_INTERFACE=lp64 \
		-DMKL_THREADING=intel_thread \
		-DMKL_LINK=${CDFMM_MKL_LINK} \
		$(if $(filter 1,${CDFMM_OPENMP}),-DCDFMM_ENABLE_OPENMP=ON -DOpenMP_CXX_FLAGS=-fopenmp -DOpenMP_CXX_LIB_NAMES=iomp5 -DOpenMP_iomp5_LIBRARY="${CDFMM_IOMP5}",-DCDFMM_ENABLE_OPENMP=OFF) \
		-DCDFMM_INSTALL_PYTHON_TO_ENV=OFF \
		-DCDFMM_BUILD_PYTHON=OFF \
		-DCDFMM_BUILD_FORTRAN_INTERFACE=OFF \
		-DCDFMM_BUILD_TESTS=OFF \
		-DCDFMM_BUILD_EXAMPLES=OFF \
		-DCDFMM_BUILD_BENCHMARKS=OFF
	CPATH= CPLUS_INCLUDE_PATH= cmake --build "${CDFMM_BUILD_DIR}" --parallel
	cmake --install "${CDFMM_BUILD_DIR}"
endif
else
	@echo "USE_CDFMM=0 -> skipping dip-fmm build"
endif

.PHONY: check-cdfmm
check-cdfmm: $(if $(filter 1,${USE_CDFMM}),cdfmm)
ifeq ($(USE_CDFMM),1)
ifeq ($(OS),Windows_NT)
	@if [ ! -f "${CDFMM_ROOT}/lib/cdfmm_c.lib" ] || [ ! -f "${CDFMM_ROOT}/bin/cdfmm_c.dll" ]; then \
		echo "ERROR: USE_CDFMM=1 but lib/cdfmm_c.lib or bin/cdfmm_c.dll is missing under ${CDFMM_ROOT}."; \
		exit 1; \
	fi
else
	@if [ ! -f "${CDFMM_ROOT}/lib/libcdfmm_c.so" ]; then \
		echo "ERROR: USE_CDFMM=1 but libcdfmm_c.so is missing under ${CDFMM_ROOT}/lib."; \
		exit 1; \
	fi
endif
	@if [ ! -f "${CDFMM_ROOT}/share/cdfmm/fortran/cdfmm_fortran.f90" ]; then \
		echo "ERROR: the installed dip-fmm Fortran wrapper is missing under ${CDFMM_ROOT}/share."; \
		exit 1; \
	fi
endif

all: $(ALL_DEPS) ${AUXMT} magnetostatic ${MICROMAG} ${COMPILE_CUDA} ${FORCEINTEGRATOR} 

standalone: magnetostatic ${MICROMAG} ${COMPILE_CUDA} ${FORCEINTEGRATOR} standalone

python: $(PY_DEPS) ${AUXMT} magnetostatic ${MICROMAG} ${COMPILE_CUDA} ${PYTHON_MODN_ALL}

python-win: $(PY_DEPS) ${PYTHON_MODN_ALL}

clean:
	cd ${AUXMT_PATH} && ${MAKE} clean
	cd ${NUM_INT_PATH} && ${MAKE} clean
	cd ${TILE_DEMAG_TENSOR_PATH} && ${MAKE} clean
	cd ${DEMAG_FIELD_PATH} && ${MAKE} clean
	cd ${MICROMAG_PATH} && ${MAKE} clean
	cd ${FORTRAN_CUDA_PATH} && ${MAKE} clean
	cd $(STANDALONE_PATH) && ${MAKE} clean
	cd $(FORCEINTEGRATOR_PATH) && ${MAKE} clean
	rm -f *${LIB_SUFFIX} *${PY_MOD_SUFFIX} ${PYTHON_LIBPATH}/*${LIB_SUFFIX} ${PYTHON_LIBPATH}/*${PY_MOD_SUFFIX}
	rm -f ${PYTHON_LIBPATH}/cdfmm_c.dll
	rm -rf ${PYTHON_LIBPATH}/build
	rm -f ${BUILD_FLAGS_FILE}

clean_full:
	cd ${AUXMT_PATH} && ${MAKE} clean
	cd ${NUM_INT_PATH} && ${MAKE} clean
	cd ${TILE_DEMAG_TENSOR_PATH} && ${MAKE} clean
	cd ${DEMAG_FIELD_PATH} && ${MAKE} clean
	cd ${MICROMAG_PATH} && ${MAKE} clean
	cd ${FORTRAN_CUDA_PATH} && ${MAKE} clean
	cd $(STANDALONE_PATH) && ${MAKE} clean
	cd $(FORCEINTEGRATOR_PATH) && ${MAKE} clean
	rm -f *${LIB_SUFFIX} *${PY_MOD_SUFFIX} ${PYTHON_LIBPATH}/*${LIB_SUFFIX} ${PYTHON_LIBPATH}/*${PY_MOD_SUFFIX}
	rm -f ${PYTHON_LIBPATH}/cdfmm_c.dll
	rm -rf ${PYTHON_LIBPATH}/build
	rm -f ${BUILD_FLAGS_FILE}

auxmt: check-config
	cd ${AUXMT_PATH} && ${MAKE} FC=${FC} FFLAGS="${FFLAGS}" USE_CVODE=${USE_CVODE} CVODE_ROOT="${CVODE_ROOT}" USE_MATLAB=${USE_MATLAB} MATLAB_INCLUDE="${MATLAB_INCLUDE}"
	${RECORD_FLAGS}

clean-build:
	rm -f ${PYTHON_LIBPATH}/*${PY_MOD_SUFFIX}
	rm -rf ${PYTHON_LIBPATH}/build

magnetostatic: check-config
	cd ${NUM_INT_PATH} && $(MAKE) FC=$(FC) FFLAGS='${FFLAGS}' USE_CVODE=$(USE_CVODE) CVODE_ROOT="$(CVODE_ROOT)" USE_MATLAB=$(USE_MATLAB) MATLAB_INCLUDE="$(MATLAB_INCLUDE)"
	cd ${TILE_DEMAG_TENSOR_PATH} && $(MAKE) FC=$(FC) FFLAGS='${FFLAGS}' USE_CVODE=$(USE_CVODE) CVODE_ROOT="$(CVODE_ROOT)" USE_MATLAB=$(USE_MATLAB) MATLAB_INCLUDE="$(MATLAB_INCLUDE)"
	cd ${DEMAG_FIELD_PATH}  && $(MAKE) FC=$(FC) FFLAGS='${FFLAGS}' USE_CVODE=$(USE_CVODE) CVODE_ROOT="$(CVODE_ROOT)" USE_MATLAB=$(USE_MATLAB) MATLAB_INCLUDE="$(MATLAB_INCLUDE)"
	${RECORD_FLAGS}

micromagnetism: check-config $(if $(filter 1,${USE_CDFMM}),check-cdfmm)
	cd ${MICROMAG_PATH} && $(MAKE) FC=$(FC) FFLAGS='${FFLAGS}' USE_CVODE=$(USE_CVODE) CVODE_ROOT="$(CVODE_ROOT)" USE_MATLAB=$(USE_MATLAB) MATLAB_INCLUDE="$(MATLAB_INCLUDE)" USE_CDFMM=$(USE_CDFMM) CDFMM_ROOT="$(CDFMM_ROOT)"
	${RECORD_FLAGS}

cuda:
	cd ${FORTRAN_CUDA_PATH} && CPATH= CPLUS_INCLUDE_PATH= $(MAKE) CPP=$(CPP) CUDA_HOST_COMPILER="$(CUDA_HOST_COMPILER)"

forceintegrator: check-config
	cd $(FORCEINTEGRATOR_PATH) && $(MAKE) FC=$(FC) FFLAGS='${FFLAGS}' MATLAB_INCLUDE="$(MATLAB_INCLUDE)"

standalone:
	cd $(STANDALONE_PATH) && $(MAKE) FC=$(FC) FFLAGS='${FFLAGS}'
	mkdir build
	cp $(STANDALONE_PATH)/MagTense.x build/MagTense.x

info:
	@echo Using Fortran compiler: $(FC)
	@echo Fortran flags: $(FFLAGS)
	@echo Linker flags: $(LDFLAGS)
	@echo MKL flags: $(MKL)
	@echo CUDA enabled: $(USE_CUDA)
	@echo CVODE enabled: $(USE_CVODE)
	@echo Micromagnetics enabled: $(USE_MICROMAG)
	@echo dip-fmm enabled: $(USE_CDFMM)
	@echo dip-fmm root: $(CDFMM_ROOT)
	@echo dip-fmm CUDA architectures: $(CDFMM_CUDA_ARCHITECTURES)
	@echo dip-fmm CUDA compiler: $(CDFMM_CUDA_COMPILER)
	@echo MATLAB enabled: $(USE_MATLAB)
	@echo MATLAB include: $(MATLAB_INCLUDE)
	@echo CVODE root: $(CVODE_ROOT)
	@echo Include paths: -I$(INCLUDE_OBJ)
	@echo Libraries: -L${MKFILE_PATH} ${LIB_OPT}



.PHONY: test
test:
	@command -v fpm >/dev/null 2>&1 || (echo "ERROR: fpm not found. Install with: conda install -c conda-forge fpm" && exit 1)
	@echo "==> Cleaning all fpm test build directories"
	@find tests -mindepth 2 -maxdepth 2 -type d -name build -exec rm -rf {} +
	@echo "==> Running all fpm test harnesses"
	cd tests && FPM_FC=$(FC) FPM_FFLAGS='$(FFLAGS)' bash run_all_fpm_tests.sh




${PYTHON_MODN_ALL}: check-config check-flags $(if $(filter 1,${USE_CDFMM}),check-cdfmm)
	${CP_LIB}
	# f2py's meson backend keeps the FFLAGS/LDFLAGS it saw when the build
	# directory was first configured and only warns ("Directory already
	# configured") when they change, so a later build with another
	# CDFMM_ROOT would silently keep the old rpath. Start from a
	# fresh build directory; only FortranToPythonIO.f90 and the wrappers are
	# compiled here, the libraries are already built.
	rm -rf ${PYTHON_LIBPATH}/build
	FC=${FC} FFLAGS=${EXTRA_FFLAGS} LDFLAGS=${LDFLAGS} \
		python -m numpy.f2py -c -m ${PYTHON_MODN} \
		--build-dir ${PYTHON_LIBPATH}/build -I${OPT} -I${INCLUDE_OBJ} \
		-L${MKFILE_PATH} ${LIB_OPT} python/FortranToPythonIO.f90 ${MKL} ${CUDA} ${CVODE} ${CDFMM}
	cp *${PY_MOD_SUFFIX} ${PYTHON_LIBPATH}/
	${CP_CDFMM_DLL}
