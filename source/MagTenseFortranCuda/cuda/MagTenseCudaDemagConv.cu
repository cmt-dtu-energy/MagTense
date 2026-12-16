// Demagnetization field of a uniform grid on the GPU, as an FFT convolution (cuFFT).
//
// On a uniform grid the cell-averaged field is H_i = sum_j N(r_i - r_j) Ms_j m_j, a convolution
// with the (Newell) tensor N, see DemagConvolution.f90 for the CPU version. Here one evaluation is
//
//     pad:      R_c = Ms * m_c in the corner of a zero-padded grid of L1 x L2 x L3,   c = x, y, z
//     forward:  C_c = FFT(R_c)                                    (real to complex, batch of three)
//     multiply: C_x = Kxx C_x + Kxy C_y + Kxz C_z  etc.           (six real kernel arrays)
//     backward: R_c = IFFT(C_c)                                   (complex to real, batch of three)
//     unpad:    H_c = the corner of R_c
//
// The transformed kernel is computed on the CPU in double precision and uploaded once. It is
// purely real, because every tensor component is either even or odd along each axis and the odd
// ones are odd along exactly two axes. Only the real part is stored, on the half spectrum of the
// real-to-complex transform, with the 1/(L1 L2 L3) of the unnormalized cuFFT transforms folded in.
//
// The arithmetic is FP32, as for the other demag paths on the GPU (Mx_s and HmX of the solver are
// single precision), which is what mumax3 uses for the same convolution.
//
// A voxelised solid (cells on a lattice that fill only part of their bounding box, see
// findVoxelLattice in DemagConvolution.f90) is the box with M = 0 on the empty sites. Its cells
// come with their box index, uploaded once (cellBox, 4 bytes per cell); pad then becomes a zeroing
// of the padded grid and a scatter of the cells, and unpad a gather. M, H and Ms hold one entry per
// cell, not per box site.
//
// Arrays are in the MagTense order ind = i + n1*( j + n2*k ), x fastest. For cuFFT this is a
// row-major array with the dimensions reversed, so the halved dimension of the real-to-complex
// transform is the fastest axis that has more than one cell. Axes with L = 1 are left out of the
// transform.
//
// The work runs on its own non-blocking stream, because the exchange field may run on the same
// GPU from an OpenMP task at the same time (MagTenseCudaExchange.cu).
//
// Set MAGTENSE_DEMAGCONV_GPU=0 to keep the convolution on the CPU in a CUDA run.
// Set MAGTENSE_DEMAGCONV_TIMING=1 to have the time per evaluation printed at the end of a run,
// split into the copy to the GPU, the convolution and the copy back (this adds two
// synchronizations per evaluation).

#include <cuda_runtime.h>
#include <cufft.h>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>

namespace {

struct DemagConvGpu {
    int n[3] = {0, 0, 0};       // cells along x, y, z
    int L[3] = {0, 0, 0};       // padded cells along x, y, z
    int Lc[3] = {0, 0, 0};      // size of the half spectrum along x, y, z
    size_t ncell = 0;           // cells: n1*n2*n3, or the number of entries of cellBox
    size_t nreal = 0;           // L1*L2*L3
    size_t ncplx = 0;           // Lc1*Lc2*Lc3
    float *K[6] = {nullptr, nullptr, nullptr, nullptr, nullptr, nullptr}; // xx, xy, xz, yy, yz, zz; ncplx each
    int kernelsSet = 0;         // bit c-1 is set when component c has been uploaded
    int *cellBox = nullptr;     // box index (from 0) of every cell of a voxelised solid; null for the whole box
    float *Ms = nullptr;        // ncell
    float *M = nullptr;         // [mx; my; mz], 3*ncell
    float *H = nullptr;         // [hx; hy; hz], 3*ncell
    float *R = nullptr;         // three padded real grids, 3*nreal
    cufftComplex *C = nullptr;  // three half spectra, 3*ncplx
    cufftHandle fw = 0, bw = 0;
    bool fwMade = false, bwMade = false;
    char *work = nullptr;       // work area shared by the two plans, which never run at the same time
    size_t bytes = 0;           // device memory held
    cudaStream_t stream = nullptr;
    bool ready = false;
    bool timing = false;        // MAGTENSE_DEMAGCONV_TIMING=1
    long long calls = 0;        // evaluations timed
    double tUp = 0.0, tConv = 0.0, tDown = 0.0; // seconds in the copy to the GPU, the convolution and the copy back
};

DemagConvGpu g_conv;

bool check( cudaError_t err, const char* what )
{
    if ( err == cudaSuccess ) return true;
    fprintf( stderr, "MagTense CUDA demag convolution: %s failed: %s\n", what, cudaGetErrorString(err) );
    return false;
}

double now()
{
    return std::chrono::duration<double>( std::chrono::steady_clock::now().time_since_epoch() ).count();
}

bool checkFft( cufftResult err, const char* what )
{
    if ( err == CUFFT_SUCCESS ) return true;
    fprintf( stderr, "MagTense CUDA demag convolution: %s failed: cuFFT error %d\n", what, (int)err );
    return false;
}

template <typename T> bool devAlloc( T** p, size_t count, const char* what )
{
    if ( !check( cudaMalloc( (void**)p, count * sizeof(T) ), what ) ) return false;
    g_conv.bytes += count * sizeof(T);
    return true;
}

// R = Ms * M in the corner of the padded grid and zero elsewhere, for the three components.
// One thread per padded cell.
__global__ void padMul( int n1, int n2, int n3, int L1, int L2, size_t ncell, size_t nreal,
                        const float* __restrict__ Ms, const float* __restrict__ M, float* __restrict__ R )
{
    const size_t p = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if ( p >= nreal ) return;
    const int i = (int)( p % L1 );
    const size_t q = p / L1;
    const int j = (int)( q % L2 );
    const int k = (int)( q / L2 );
    float rx = 0.0f, ry = 0.0f, rz = 0.0f;
    if ( i < n1 && j < n2 && k < n3 ) {
        const size_t s = i + (size_t)n1 * ( j + (size_t)n2 * k );
        const float ms = Ms[s];
        rx = ms * M[s];
        ry = ms * M[ncell + s];
        rz = ms * M[2 * ncell + s];
    }
    R[p] = rx;
    R[nreal + p] = ry;
    R[2 * nreal + p] = rz;
}

// Index in the padded grid of the box site b (from 0, x fastest)
__device__ __forceinline__ size_t paddedIndex( int b, int n1, int n2, int L1, int L2 )
{
    const int i = b % n1;
    const int q = b / n1;
    const int j = q % n2;
    const int k = q / n2;
    return i + (size_t)L1 * ( j + (size_t)L2 * k );
}

// R = Ms * M on the sites of the cells of a voxelised solid, for the three components. R must be
// zero beforehand. One thread per cell.
__global__ void scatterMul( int n1, int n2, int L1, int L2, size_t ncell, size_t nreal,
                            const int* __restrict__ cellBox, const float* __restrict__ Ms,
                            const float* __restrict__ M, float* __restrict__ R )
{
    const size_t s = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if ( s >= ncell ) return;
    const size_t p = paddedIndex( cellBox[s], n1, n2, L1, L2 );
    const float ms = Ms[s];
    R[p] = ms * M[s];
    R[nreal + p] = ms * M[ncell + s];
    R[2 * nreal + p] = ms * M[2 * ncell + s];
}

// H = R on the sites of the cells of a voxelised solid. One thread per cell.
__global__ void gather( int n1, int n2, int L1, int L2, size_t ncell, size_t nreal,
                        const int* __restrict__ cellBox, const float* __restrict__ R, float* __restrict__ H )
{
    const size_t s = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if ( s >= ncell ) return;
    const size_t p = paddedIndex( cellBox[s], n1, n2, L1, L2 );
    H[s] = R[p];
    H[ncell + s] = R[nreal + p];
    H[2 * ncell + s] = R[2 * nreal + p];
}

// C = K C with the symmetric real 3x3 kernel, for every point of the half spectrum
__global__ void kernMul( size_t ncplx, const float* __restrict__ Kxx, const float* __restrict__ Kxy,
                         const float* __restrict__ Kxz, const float* __restrict__ Kyy,
                         const float* __restrict__ Kyz, const float* __restrict__ Kzz, cufftComplex* C )
{
    const size_t p = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if ( p >= ncplx ) return;
    const cufftComplex mx = C[p], my = C[ncplx + p], mz = C[2 * ncplx + p];
    const float kxx = Kxx[p], kxy = Kxy[p], kxz = Kxz[p], kyy = Kyy[p], kyz = Kyz[p], kzz = Kzz[p];
    cufftComplex hx, hy, hz;
    hx.x = kxx * mx.x + kxy * my.x + kxz * mz.x;
    hx.y = kxx * mx.y + kxy * my.y + kxz * mz.y;
    hy.x = kxy * mx.x + kyy * my.x + kyz * mz.x;
    hy.y = kxy * mx.y + kyy * my.y + kyz * mz.y;
    hz.x = kxz * mx.x + kyz * my.x + kzz * mz.x;
    hz.y = kxz * mx.y + kyz * my.y + kzz * mz.y;
    C[p] = hx;
    C[ncplx + p] = hy;
    C[2 * ncplx + p] = hz;
}

// H = the corner of the padded grid that holds the cells, for the three components.
// One thread per cell.
__global__ void unpad( int n1, int n2, int L1, int L2, size_t ncell, size_t nreal,
                       const float* __restrict__ R, float* __restrict__ H )
{
    const size_t s = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if ( s >= ncell ) return;
    const int i = (int)( s % n1 );
    const size_t q = s / n1;
    const int j = (int)( q % n2 );
    const int k = (int)( q / n2 );
    const size_t p = i + (size_t)L1 * ( j + (size_t)L2 * k );
    H[s] = R[p];
    H[ncell + s] = R[nreal + p];
    H[2 * ncell + s] = R[2 * nreal + p];
}

unsigned int blocksFor( size_t count, int block )
{
    return (unsigned int)( ( count + block - 1 ) / block );
}

// A batch of three transforms over the axes that have more than one padded cell. The work area
// is not allocated here: the two plans share one (see cu_demagconv_init).
bool makePlan( cufftHandle* plan, bool* made, cufftType type, size_t* workSize )
{
    long long dims[3];
    int rank = 0;
    for ( int a = 2; a >= 0; --a ) {       // slowest axis first
        if ( g_conv.L[a] > 1 ) dims[rank++] = g_conv.L[a];
    }
    if ( !checkFft( cufftCreate( plan ), "cufftCreate" ) ) return false;
    *made = true;
    return checkFft( cufftSetAutoAllocation( *plan, 0 ), "cufftSetAutoAllocation" )
        && checkFft( cufftMakePlanMany64( *plan, rank, dims, nullptr, 1, 0, nullptr, 1, 0, type, 3, workSize ),
                     "cufftMakePlanMany64" )
        && checkFft( cufftSetStream( *plan, g_conv.stream ), "cufftSetStream" );
}

} // namespace

extern "C" {

void cu_demagconv_destroy()
{
    if ( g_conv.stream ) cudaStreamSynchronize( g_conv.stream );
    if ( g_conv.timing && g_conv.calls > 0 ) {
        const double ms = 1.0e3 / g_conv.calls;
        fprintf( stderr, "MagTense CUDA demag convolution: %lld evaluations of %zu cells, per evaluation: "
                 "%.3f ms copy to the GPU, %.3f ms convolution, %.3f ms copy back\n", g_conv.calls, g_conv.ncell,
                 g_conv.tUp * ms, g_conv.tConv * ms, g_conv.tDown * ms );
    }
    if ( g_conv.fwMade ) cufftDestroy( g_conv.fw );
    if ( g_conv.bwMade ) cufftDestroy( g_conv.bw );
    for ( int c = 0; c < 6; ++c ) cudaFree( g_conv.K[c] );
    cudaFree( g_conv.cellBox );
    cudaFree( g_conv.Ms );
    cudaFree( g_conv.M );
    cudaFree( g_conv.H );
    cudaFree( g_conv.R );
    cudaFree( g_conv.C );
    cudaFree( g_conv.work );
    if ( g_conv.stream ) cudaStreamDestroy( g_conv.stream );
    g_conv = DemagConvGpu();
}

// Allocates the device arrays and makes the FFT plans.
// n and L are the number of cells and of padded cells along x, y and z (of the bounding box for a
// voxelised solid). nmap is 0 when the cells are the whole box; otherwise it is the number of
// cells and cellBox holds their box indices, counted from 0 (cellBox is not read when nmap is 0).
// Ms is the saturation magnetization of every cell. On return Lc holds the size of the half
// spectrum along x, y and z, which is the layout cu_demagconv_set_kernel expects, and bytes the
// device memory held.
// Returns 0 on success, 1 when disabled by MAGTENSE_DEMAGCONV_GPU=0 and -1 on an error, in which
// case nothing stays allocated and the caller uses the CPU.
int cu_demagconv_init( const int* n, const int* L, const int* nmap, const int* cellBox, const float* Ms,
                       int* Lc, double* bytes )
{
    const char* env = getenv( "MAGTENSE_DEMAGCONV_GPU" );
    if ( env && strcmp( env, "0" ) == 0 ) return 1;

    cu_demagconv_destroy();

    bool halved = false;
    for ( int a = 0; a < 3; ++a ) {
        if ( n[a] < 1 || L[a] < n[a] ) return -1;
        g_conv.n[a] = n[a];
        g_conv.L[a] = L[a];
        g_conv.Lc[a] = L[a];
        // the real-to-complex transform halves the fastest of the transformed axes
        if ( !halved && L[a] > 1 ) {
            g_conv.Lc[a] = L[a] / 2 + 1;
            halved = true;
        }
        Lc[a] = g_conv.Lc[a];
    }
    // a single cell has nothing to transform
    if ( !halved ) return -1;
    const size_t nbox = (size_t)n[0] * n[1] * n[2];
    if ( *nmap < 0 || (size_t)*nmap > nbox ) return -1;
    g_conv.ncell = *nmap > 0 ? (size_t)*nmap : nbox;
    g_conv.nreal = (size_t)L[0] * L[1] * L[2];
    g_conv.ncplx = (size_t)g_conv.Lc[0] * g_conv.Lc[1] * g_conv.Lc[2];

    size_t wsFw = 0, wsBw = 0;
    bool ok = check( cudaStreamCreateWithFlags( &g_conv.stream, cudaStreamNonBlocking ), "cudaStreamCreate" );
    for ( int c = 0; c < 6 && ok; ++c ) ok = devAlloc( &g_conv.K[c], g_conv.ncplx, "cudaMalloc kernel" );
    if ( *nmap > 0 ) {
        ok = ok && devAlloc( &g_conv.cellBox, g_conv.ncell, "cudaMalloc cell map" )
            && check( cudaMemcpy( g_conv.cellBox, cellBox, g_conv.ncell * sizeof(int), cudaMemcpyHostToDevice ),
                      "copy cell map" );
    }
    ok = ok && devAlloc( &g_conv.Ms, g_conv.ncell, "cudaMalloc Ms" )
        && devAlloc( &g_conv.M, 3 * g_conv.ncell, "cudaMalloc M" )
        && devAlloc( &g_conv.H, 3 * g_conv.ncell, "cudaMalloc H" )
        && devAlloc( &g_conv.R, 3 * g_conv.nreal, "cudaMalloc padded grid" )
        && devAlloc( &g_conv.C, 3 * g_conv.ncplx, "cudaMalloc spectrum" )
        && makePlan( &g_conv.fw, &g_conv.fwMade, CUFFT_R2C, &wsFw )
        && makePlan( &g_conv.bw, &g_conv.bwMade, CUFFT_C2R, &wsBw );
    if ( ok ) {
        const size_t ws = wsFw > wsBw ? wsFw : wsBw;
        if ( ws > 0 ) ok = devAlloc( &g_conv.work, ws, "cudaMalloc FFT work area" );
        ok = ok && checkFft( cufftSetWorkArea( g_conv.fw, g_conv.work ), "cufftSetWorkArea" )
            && checkFft( cufftSetWorkArea( g_conv.bw, g_conv.work ), "cufftSetWorkArea" );
    }
    ok = ok && check( cudaMemcpy( g_conv.Ms, Ms, g_conv.ncell * sizeof(float), cudaMemcpyHostToDevice ), "copy Ms" );
    if ( !ok ) {
        cu_demagconv_destroy();
        return -1;
    }
    env = getenv( "MAGTENSE_DEMAGCONV_TIMING" );
    g_conv.timing = ( env && strcmp( env, "1" ) == 0 );
    *bytes = (double)g_conv.bytes;
    return 0;
}

// Uploads one component of the transformed kernel: comp = 1..6 for xx, xy, xz, yy, yz, zz, and K
// its real part on the half spectrum (Lc1 x Lc2 x Lc3, x fastest), already divided by L1*L2*L3.
// The convolution is ready once all six are there. Returns 0 on success and -1 otherwise.
int cu_demagconv_set_kernel( const int* comp, const float* K )
{
    if ( g_conv.ncplx == 0 || *comp < 1 || *comp > 6 ) return -1;
    if ( !check( cudaMemcpy( g_conv.K[*comp - 1], K, g_conv.ncplx * sizeof(float), cudaMemcpyHostToDevice ),
                 "copy kernel" ) ) return -1;
    g_conv.kernelsSet |= 1 << ( *comp - 1 );
    g_conv.ready = ( g_conv.kernelsSet == 63 );
    return 0;
}

// H = N * ( Ms m ) for the unit magnetization m of every cell. Returns 0 on success and -1 on an
// error.
int cu_demagconv_apply( const float* Mx, const float* My, const float* Mz, float* Hx, float* Hy, float* Hz )
{
    if ( !g_conv.ready ) return -1;
    const size_t nc = g_conv.ncell;
    const size_t bytes = nc * sizeof(float);
    const int block = 256;
    cudaStream_t s = g_conv.stream;

    const double t0 = g_conv.timing ? now() : 0.0;
    cudaMemcpyAsync( g_conv.M,          Mx, bytes, cudaMemcpyHostToDevice, s );
    cudaMemcpyAsync( g_conv.M + nc,     My, bytes, cudaMemcpyHostToDevice, s );
    cudaMemcpyAsync( g_conv.M + 2 * nc, Mz, bytes, cudaMemcpyHostToDevice, s );
    double t1 = 0.0, t2 = 0.0;
    if ( g_conv.timing ) {
        cudaStreamSynchronize( s );
        t1 = now();
    }

    if ( g_conv.cellBox ) {
        // A voxelised solid: zero the padded grid, then put the cells on their sites
        if ( !check( cudaMemsetAsync( g_conv.R, 0, 3 * g_conv.nreal * sizeof(float), s ), "zero padded grid" ) )
            return -1;
        scatterMul<<< blocksFor( nc, block ), block, 0, s >>>( g_conv.n[0], g_conv.n[1], g_conv.L[0], g_conv.L[1],
            nc, g_conv.nreal, g_conv.cellBox, g_conv.Ms, g_conv.M, g_conv.R );
    } else {
        padMul<<< blocksFor( g_conv.nreal, block ), block, 0, s >>>( g_conv.n[0], g_conv.n[1], g_conv.n[2],
            g_conv.L[0], g_conv.L[1], nc, g_conv.nreal, g_conv.Ms, g_conv.M, g_conv.R );
    }
    // A launch failure (e.g. no kernel image for the device) is reported here and not by the
    // synchronization below
    if ( !check( cudaGetLastError(), "pad kernel launch" ) ) return -1;

    if ( !checkFft( cufftExecR2C( g_conv.fw, g_conv.R, g_conv.C ), "forward FFT" ) ) return -1;

    kernMul<<< blocksFor( g_conv.ncplx, block ), block, 0, s >>>( g_conv.ncplx, g_conv.K[0], g_conv.K[1],
        g_conv.K[2], g_conv.K[3], g_conv.K[4], g_conv.K[5], g_conv.C );
    if ( !check( cudaGetLastError(), "kernel multiplication launch" ) ) return -1;

    if ( !checkFft( cufftExecC2R( g_conv.bw, g_conv.C, g_conv.R ), "backward FFT" ) ) return -1;

    if ( g_conv.cellBox ) {
        gather<<< blocksFor( nc, block ), block, 0, s >>>( g_conv.n[0], g_conv.n[1], g_conv.L[0], g_conv.L[1],
            nc, g_conv.nreal, g_conv.cellBox, g_conv.R, g_conv.H );
    } else {
        unpad<<< blocksFor( nc, block ), block, 0, s >>>( g_conv.n[0], g_conv.n[1], g_conv.L[0], g_conv.L[1],
            nc, g_conv.nreal, g_conv.R, g_conv.H );
    }
    if ( !check( cudaGetLastError(), "unpad kernel launch" ) ) return -1;
    if ( g_conv.timing ) {
        cudaStreamSynchronize( s );
        t2 = now();
    }

    cudaMemcpyAsync( Hx, g_conv.H,          bytes, cudaMemcpyDeviceToHost, s );
    cudaMemcpyAsync( Hy, g_conv.H + nc,     bytes, cudaMemcpyDeviceToHost, s );
    cudaMemcpyAsync( Hz, g_conv.H + 2 * nc, bytes, cudaMemcpyDeviceToHost, s );
    if ( !check( cudaStreamSynchronize( s ), "demag convolution" ) ) return -1;
    if ( g_conv.timing ) {
        g_conv.calls++;
        g_conv.tUp += t1 - t0;
        g_conv.tConv += t2 - t1;
        g_conv.tDown += now() - t2;
    }
    return 0;
}

}
