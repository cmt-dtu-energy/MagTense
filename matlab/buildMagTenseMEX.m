function buildMagTenseMEX(options)
%use clear all as this also clears dependencies to the .mex files and thus they can be overwritten

arguments
    options.USE_RELEASE {mustBeNumericOrLogical} = true;
    options.USE_CUDA {mustBeNumericOrLogical}    = true;
    options.USE_CVODE {mustBeNumericOrLogical}   = true;
    %--- The FMM demagnetization backend, dip-fmm. The libraries have to be built
    %--- with it too: by the root Makefile, which also builds and installs
    %--- dip-fmm, or by a Visual Studio configuration without "_no_FMM". See
    %--- 'Demag field - FMM' in the TechManual.
    options.USE_FMM {mustBeNumericOrLogical}     = false;
    %--- Install folder of dip-fmm (the one holding lib and bin). The default
    %--- is that of a dip-fmm checkout next to the MagTense repository.
    options.fmm_root      = '../../dip-fmm/local';

    %--- Set the right include paths on Windows or allow the user to set them manually
    options.mkl_include   = '"C:\Program Files (x86)\Intel\oneAPI\mkl\latest\include"';
    options.mkl_lp64      = '"C:\Program Files (x86)\Intel\oneAPI\mkl\latest\include\mkl\intel64\lp64"';
    options.mkl_lib       = '"C:\Program Files (x86)\Intel\oneAPI\mkl\latest\lib"';
    %--- CUDA 13 keeps the import libraries in lib\x64, as the standalone
    %--- toolkit always has. A Conda environment puts them in
    %--- <env>\Library\lib\x64 instead, so pass that as cuda_root when linking
    %--- against the Conda toolkit rather than a standalone installation - up
    %--- to CUDA 12 they sat directly in <env>\Library\lib and were picked up
    %--- from the mkl_lib search path by accident.
    options.cuda_root     = '"C:\Program Files\NVIDIA GPU Computing Toolkit\CUDA\v13.3\lib\x64"';
    options.cvode_include = '"C:\Program Files (x86)\sundials-7.2.1\fortran"';
    options.cvode_lib     = '"C:\Program Files (x86)\sundials-7.2.1\lib"';

    options.VS_STUDIO {mustBeNumericOrLogical} = false;
end

%--- Unpack the options
USE_RELEASE   = options.USE_RELEASE;
USE_CUDA      = options.USE_CUDA;
USE_CVODE     = options.USE_CVODE;
USE_FMM       = options.USE_FMM;
VS_STUDIO     = options.VS_STUDIO;

pause_time = 1; %Time to wait between making and moving the generated files
mex_root                    = '../source/MagTenseMEX/';
AuxMT_path                  = '../source/AuxMT';
NumericalIntegration_path   = '../source/NumericalIntegration';
DemagField_path             = '../source/DemagField';
TileDemagTensor_path        = '../source/TileDemagTensor';
MagTenseMicroMag_path       = '../source/MagTenseMicroMag';
ForceIntegrator_path        = '../source/MagneticForceIntegrator';
FortranCuda_path            = '../source/MagTenseFortranCuda/cuda';

if (ispc)
    MKL_STATIC = true;
    mkl_include   = options.mkl_include;
    mkl_lp64      = options.mkl_lp64;
    mkl_lib       = options.mkl_lib;
    cuda_root     = options.cuda_root;
    cvode_include = options.cvode_include;
    cvode_lib     = options.cvode_lib;
    mex_suffix = 'w';
else
    VS_STUDIO = false;
    MKL_STATIC = true;
    
    %--- The CONDA installation directory
    pre_str = getenv('CONDA_PREFIX');

    if (isempty(pre_str))
        %--- Check if miniconda is in /usr/share or in the users home
        share_dir = system('ls /usr/share/miniconda/envs/magtense-env/');
    
        if (share_dir == 0)
            pre_str = '/usr/share/miniconda/envs/magtense-env';
        else
            %--- Get the username of the current user, which is where the miniconda is installed
            [~,username] = system('whoami');
            user = username(1:(end-1));
            pre_str = ['/home/' user '/miniconda3/envs/magtense-env'];
        end
    else
        %--- CONDA_PREFIX is the environment itself when one is active, whatever its
        %--- name; only a base installation needs the default environment appended
        if isempty(strfind(pre_str,'magtense-env')) && ~isfile([pre_str '/bin/ifx'])
            pre_str = [pre_str '/envs/magtense-env'];
        end
    end

    compiler_root = pre_str;
    mkl_root = pre_str;
    mkl_lib = [pre_str '/lib'];
    cuda_root = [pre_str '/lib'];
    cvode_include = '/home/runner/work/MagTense/MagTense/cvode/fortran';
    cvode_lib = '/home/runner/work/MagTense/MagTense/cvode/lib';
    mex_suffix = 'a';
end

if (USE_RELEASE)
    DEBUG = '';
    BUILD = '/x64/Release';
else
    DEBUG = '-g';
    BUILD = '/x64/Debug';
end

if (VS_STUDIO)
    BUILD_AuxMT = [BUILD ' '];
else
    BUILD_AuxMT = ' ';
end

if (USE_CUDA)
    if (ispc)
        CUDA = ['-L' cuda_root ' -lcublas -lcudart -lcuda -lcusparse -lcufft'];
        % if (VS_STUDIO)
            OBJS = ['OBJS="$OBJS ' FortranCuda_path '/MagTenseCudaBlasICLWrapper.obj ' FortranCuda_path '/MagTenseCudaBlas.obj ' FortranCuda_path '/MagTenseCudaExchange.obj ' FortranCuda_path '/MagTenseCudaDemagConv.obj" '];
        % else
            % OBJS = ['OBJS="$OBJS ' FortranCuda_path '/MagTenseCudaBlasICLWrapper.o ' FortranCuda_path '/MagTenseCudaBlas.o" '];
        % end
    else
        CUDA = ['-Wl,-Bdynamic ' '-L' cuda_root ' -lcublas -lcudart -lcusparse -lcufft'];
        OBJS = ['OBJS="$OBJS ' FortranCuda_path '/MagTenseCudaBlasICLWrapper.o ' FortranCuda_path '/MagTenseCudaBlas.o ' FortranCuda_path '/MagTenseCudaExchange.o ' FortranCuda_path '/MagTenseCudaDemagConv.o" '];
    end
    BUILD_MagTenseMicroMag = BUILD;
else
    CUDA = '';
    OBJS = '';
    if (VS_STUDIO)
        BUILD_MagTenseMicroMag = [BUILD '_no_CUDA'];
    else
        BUILD_MagTenseMicroMag = BUILD;
    end
end

if (USE_CVODE)
    CVODE_include = join([' -I' cvode_include ' -I/home/runner/work/MagTense/MagTense/cvode/include/cvode'], '');
    
    if (ispc)
        CVODE = ['-L' cvode_lib ' -lsundials_core_static -lsundials_cvode_static -lsundials_fcore_mod -lsundials_fcvode_mod_static -lsundials_fnvecserial_mod_static -lsundials_fsunmatrixdense_mod_static -lsundials_fsunlinsolspgmr_mod_static'];
    else
        CVODE = [' -Wl,--start-group ' cvode_lib '/libsundials_core.a ' cvode_lib '/libsundials_cvode.a ' cvode_lib '/libsundials_fcore_mod.a ' cvode_lib '/libsundials_fcvode_mod.a ' cvode_lib '/libsundials_fnvecserial_mod.a ' cvode_lib '/libsundials_fsunmatrixdense_mod.a ' cvode_lib '/libsundials_fsunlinsolspgmr_mod.a' ' -Wl,--end-group'];
    end
else
    CVODE_include = '';
    CVODE = '';
    if (VS_STUDIO)
        BUILD = [BUILD '_no_CVODE'];
        BUILD_MagTenseMicroMag = [BUILD_MagTenseMicroMag '_no_CVODE'];
    end
end

if (USE_FMM)
    %--- The absolute path: on Linux it also becomes the run path of the MEX files
    fmm_dir = dir(fullfile(char(options.fmm_root), 'lib'));
    if (isempty(fmm_dir))
        error('buildMagTenseMEX:fmmRoot', ...
              'USE_FMM is set, but there is no dip-fmm installation (lib folder) under %s', ...
              char(options.fmm_root));
    end
    fmm_lib = fmm_dir(1).folder;
    if (ispc)
        FMM = [' -L"' fmm_lib '" -lcdfmm_c'];
    else
        FMM = ['-L' fmm_lib ' -lcdfmm_c -Wl,-rpath,' fmm_lib];
    end
else
    FMM = '';
    if (VS_STUDIO)
        BUILD_MagTenseMicroMag = [BUILD_MagTenseMicroMag '_no_FMM'];
    end
end

if (VS_STUDIO)
    BUILD = [BUILD ' '];
    BUILD_MagTenseMicroMag = [BUILD_MagTenseMicroMag ' '];
else
    BUILD = ' ';
    BUILD_MagTenseMicroMag = ' ';
end

if (ispc)
    DEFINES = '-R2018a';
    FFLAGS = 'COMPFLAGS="$COMPFLAGS /free /nologo /real-size:64 /O2 /assume:nocc_omp /Qopenmp /fpp /fpe:0 /fp:source /fp:precise"';
    if (USE_CUDA)
        FFLAGS = [FFLAGS(1:(end-1)) ' /libs:static"'];
    end
    INCLUDE = ['-I' mkl_include ' -I' mkl_lp64 ' -I' NumericalIntegration_path BUILD ' -I' AuxMT_path BUILD_AuxMT ' -I' DemagField_path BUILD '-I' TileDemagTensor_path ...
        BUILD '-I' MagTenseMicroMag_path BUILD_MagTenseMicroMag '-I' ForceIntegrator_path BUILD CVODE_include];
    LIBS = ['-L' MagTenseMicroMag_path BUILD_MagTenseMicroMag '-lMagTenseMicroMag -L' DemagField_path BUILD ...
        ' -lDemagField -L' TileDemagTensor_path BUILD ' -lTileDemagTensor -L' AuxMT_path BUILD_AuxMT ...
        ' -lAuxMT -L' NumericalIntegration_path BUILD ...
        ' -lNumericalIntegration -L' ForceIntegrator_path BUILD ' -lMagneticForceIntegrator'];
    
    if (MKL_STATIC)
        MKL = ['-L' mkl_lib ' -lmkl_intel_thread -lmkl_core -lmkl_intel_lp64 -lmkl_blas95_lp64 -llibiomp5md'];
    else
        MKL = ['-L' mkl_lib ' -lmkl_rt -lmkl_blas95_lp64'];
    end
else
    DEFINES = ['FC="' compiler_root '/bin/ifx" DEFINES="-DMATLAB_DEFAULT_RELEASE=R2018a"'];
    INCLUDE = ['INCLUDE="$INCLUDE -I' AuxMT_path ' -I'  NumericalIntegration_path ' -I' DemagField_path ...
        ' -I' TileDemagTensor_path ' -I' MagTenseMicroMag_path ' -I' ForceIntegrator_path ... 
        ' -I' mkl_root '/include' ' -I' mkl_root '/include/intel64/lp64'];
    LIBS = ['LINKLIBS=''$LINKLIBS ' '-L' MagTenseMicroMag_path ' -lMagTenseMicroMag -L' ...
        ForceIntegrator_path ' -lMagneticForceIntegrator -L' DemagField_path ' -lDemagField -L' ...
        TileDemagTensor_path ' -lTileDemagTensor -L' NumericalIntegration_path ' -lNumericalIntegration -L' ...
        AuxMT_path ' -lAuxMT'''];
    if (MKL_STATIC)
        LIBS = [LIBS(1:(end-1)) ' ' mkl_lib '/libmkl_blas95_lp64.a -Wl,--start-group ' ...
               mkl_lib '/libmkl_intel_lp64.a ' mkl_lib '/libmkl_intel_thread.a ' ...
               mkl_lib '/libmkl_core.a -Wl,--end-group -liomp5 -lpthread -lm -ldl -static-intel'''];
        MKL = [];
        %INCLUDE = [INCLUDE '/include/intel64/lp64 '];
    else
        MKL = ['-L' mkl_root '/lib/intel64 -lmkl_rt -lpthread -lm -ldl '];
        if (USE_CUDA)
            INCLUDE = [INCLUDE '/include/intel64/lp64 '];
            MKL = [MKL '-lmkl_blas95_lp64'];
        else
            FFLAGS = [FFLAGS '-i8 '];
            INCLUDE = [INCLUDE '/include/intel64/ilp64 '];
            MKL = [MKL '-lmkl_blas95_ilp64'];
        end
    end

    %Be sure to include the libraries under the ' in the string
    if (USE_CUDA)
        LIBS = [LIBS(1:(end-1)) ' ' CUDA ''''];
        CUDA = '';
    end
    if (USE_CVODE)
        LIBS = [LIBS(1:(end-1)) ' ' CVODE ''''];
        CVODE = '';
    end
    if (USE_FMM)
        LIBS = [LIBS(1:(end-1)) ' ' FMM ''''];
        FMM = '';
    end
    INCLUDE = [INCLUDE CVODE_include '"'];
    FFLAGS = ['FFLAGS="-O3 -fpp -real-size 64 -fpe0 -fp-model=source -fPIC -nologo -diag-disable 10006"'];
end

LINKFLAGS = ' LINKFLAGS="$LINKFLAGS /DEFAULTLIB:msvcrt.lib"';

%%------------------------------------------------------------------
%%--------------- Build the MEX files ------------------------------
%%----------------------------------- ------------------------------
names = ["MagTenseLandauLifshitzSolver", "IterateMagnetization", "getHFromTiles", "getNFromTile", "getMagForce"]; 
if (~USE_CUDA)
    names(1) = "MagTenseLandauLifshitzSolverNoCUDA";
end
 
for i = 1:length(names)
    if names(i) == "MagTenseLandauLifshitzSolverNoCUDA"
        source = [mex_root "MagTenseLandauLifshitzSolver_mex.f90"];
        orig_name = "MagTenseLandauLifshitzSolver";
    else
        source = [mex_root names(i) '_mex.f90'];
        orig_name = names(i);
    end
    mex_str = ['mex' DEBUG DEFINES FFLAGS INCLUDE OBJS LIBS MKL CUDA CVODE FMM LINKFLAGS join(source, '')];

    disp(join(mex_str, ' '))
    eval_MEX(join(mex_str, ' '))
    pause(pause_time)
    movefile(join([orig_name '_mex.mex' mex_suffix '64'], ''), join(['MEX_files/' names(i) '_mex.mex' mex_suffix '64'], ''));

    %--- Move the debug pdb files as well
    if (~USE_RELEASE)
        pause(pause_time)
        movefile(join([orig_name '_mex.mex' mex_suffix '64.pdb'], ''), join(['MEX_files/' names(i) '_mex.mex' mex_suffix '64.pdb'], ''));
    end
end

%--- Windows has no run path: the MEX files find cdfmm_c.dll because it sits next to them
if (USE_FMM && ispc)
    copyfile(fullfile(fileparts(fmm_lib), 'bin', 'cdfmm_c.dll'), 'MEX_files/');
end

end

function eval_MEX(mex_str)
try
    eval(mex_str);
catch ME
    if (length(ME.message(:)) > 117)
        if (strcmp(ME.message(91:117),'mt : general error c101008d'))
            fail_mex = true; 
            while fail_mex
                try 
                    disp('Microsoft manifest tool error - retrying')
                    eval(mex_str); 
                    fail_mex = false; 
                catch
                    continue
                end
            end
        else
            disp(ME.message)
            rethrow(ME)
        end
    else
        disp(ME.message)
        rethrow(ME)
    end
end
end