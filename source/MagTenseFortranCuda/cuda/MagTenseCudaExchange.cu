// Exchange field on the GPU.
//
// The exchange field is a sparse matrix-vector product H_j = diag(s) * A_exch * m, applied to the
// three components of m. On the CPU this is three MKL products, which inside the OpenMP task that
// computeHeff runs it in are sequential, and which read the matrix three times. Here the row
// scaling s = 2*Jfact is folded into the values once at initialization, and one kernel reads each
// row once and produces all three components. The arithmetic is FP64, as on the CPU: the exchange
// field is the Laplacian of a nearly uniform m, which loses too many digits in FP32.
//
// The kernel runs on its own non-blocking stream, because computeHeff calls it from an OpenMP task
// while the main thread may be running the dip-fmm demag field on the same GPU.
//
// The Dzyaloshinskii-Moriya field, when there is one, is a second sparse product on the same
// vectors, H += diag(s_d) * A_dmi * [mx; my; mz] with a 3n x 3n operator that couples the
// components. It is uploaded after the exchange operator (cu_exchange_dmi_init) and then added by
// a second kernel on the same stream, between the exchange kernel and the copy back.
//
// Row dictionary. On a uniform grid the rows of the operator repeat: a row is a list of column
// offsets from its own cell and of values, and cells with the same neighbourhood (interior, a
// face, an edge, a corner, and the same materials) have the same list. When the operator has few
// distinct rows, each distinct row is stored once and a cell holds a two-byte index to its row,
// instead of its column indices and values (about 88 bytes for seven entries). The kernel sums a
// row in the same order with the same values, so the field is bit for bit that of the CSR form.
// An operator with many distinct rows (an unstructured mesh, or a saturation magnetization or
// exchange stiffness that differs from cell to cell) keeps the CSR form.
//
// Windows. With the row dictionary a row only reads cells within a fixed distance of its own, so
// the product is done one block of rows at a time: the part of m the block reads is uploaded, the
// kernel runs on it and the block of the field is copied back. The device then holds two windows
// instead of all of m and of the field (48 bytes per cell), and every row is summed exactly as in
// one pass. The DMI operator couples all cells, so uploading it switches back to full vectors.
//
// Direct construction. On a uniform grid the caller can hand over the rows themselves, a block
// of cells at a time, as column offsets and values (cu_exchange_dict_begin, _rows, _finish).
// The dictionary is then built without the operator ever existing in CSR form, which is about
// 84 bytes per cell on the host and whose 32-bit entry count limits the grid to 674^3 cells.
//
// Set MAGTENSE_EXCHANGE_GPU=0 to keep the exchange field on the CPU in a CUDA run,
// MAGTENSE_EXCHANGE_GPU_CSR=1 to keep the CSR form on the GPU, and MAGTENSE_EXCHANGE_GPU_WINDOW to
// the number of rows per window (default 4194304; 0 keeps the full vectors on the GPU).
// Host arrays. The magnetization and the field are the solver's own double precision arrays, 24
// bytes per cell in each direction, and copying them took far longer than the product (38 ms
// against 0.3 ms for 2.7 million cells next to a dip-fmm demag field). The six arrays are
// therefore page-locked where they are (cudaHostRegister) the first time they are seen, which
// lets the copies run as direct transfers; no host memory is added. They are released in
// cu_exchange_destroy, which the solver calls before the arrays go away. Arrays that cannot be
// locked, or that keep changing address, are copied as before. MAGTENSE_EXCHANGE_PIN=0 turns the
// locking off.
//
// Set MAGTENSE_EXCHANGE_TIMING=1 to have the time per evaluation printed at the end of a run,
// split into the copy to the GPU, the product and the copy back (full vectors only; this adds
// two synchronizations per evaluation).

#include <cuda_runtime.h>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <unordered_map>
#include <vector>

namespace {

struct ExchangeGpu {
    int n = 0;
    int nnz = 0;
    int *rowptr = nullptr;
    int *cols = nullptr;
    double *vals = nullptr;
    // Row dictionary, used instead of rowptr/cols/vals when the operator has few distinct rows
    int patterns = 0;               // number of distinct rows, 0: CSR form
    int stride = 0;                 // entries reserved per distinct row
    unsigned short *token = nullptr; // distinct row of every cell, n
    int *plen = nullptr;            // entries of every distinct row, patterns
    int *poff = nullptr;            // column minus row of every entry, patterns*stride
    double *pval = nullptr;         // value of every entry, patterns*stride
    double *M = nullptr;    // [mx; my; mz], 3n, or 3*wcols with windows
    double *H = nullptr;    // [hx; hy; hz], 3n, or 3*window with windows
    int window = 0;         // rows per window, 0: full vectors
    int wcols = 0;          // cells of m one window can read: window + omax - omin
    int omin = 0;           // smallest and largest column offset of any distinct row
    int omax = 0;
    int dnnz = 0;           // DMI operator, 3n rows, optional
    int *drowptr = nullptr;
    int *dcols = nullptr;
    double *dvals = nullptr;
    bool dmi = false;
    cudaStream_t stream = nullptr;
    bool ready = false;
    bool timing = false;    // MAGTENSE_EXCHANGE_TIMING=1
    bool pin = true;        // MAGTENSE_EXCHANGE_PIN=0 turns it off
    const void* pinned[6] = {nullptr, nullptr, nullptr, nullptr, nullptr, nullptr}; // page-locked host arrays
    const void* seen[6] = {nullptr, nullptr, nullptr, nullptr, nullptr, nullptr};   // host arrays of the last call
    int moved = 0;          // calls whose host arrays differed from those of the call before
    long long calls = 0;    // evaluations timed
    double tUp = 0.0, tMul = 0.0, tDown = 0.0; // seconds in the copy to the GPU, the product and the copy back
};

ExchangeGpu g_exch;

// Host state of a direct construction of the row dictionary (cu_exchange_dict_*)
struct DictionaryBuild {
    bool active = false;
    int n = 0;
    int stride = 0;
    long long entries = 0;
    std::vector<unsigned short> token;
    std::vector<int> plen, poff;
    std::vector<double> pval;
    std::unordered_map<uint64_t, std::vector<int>> byHash;
};

DictionaryBuild g_build;

double now()
{
    return std::chrono::duration<double>( std::chrono::steady_clock::now().time_since_epoch() ).count();
}

void unpinHostArrays()
{
    for ( int k = 0; k < 6; ++k ) {
        if ( g_exch.pinned[k] ) cudaHostUnregister( const_cast<void*>( g_exch.pinned[k] ) );
        g_exch.pinned[k] = nullptr;
    }
    cudaGetLastError();
}

// Page-locks the six host arrays of n doubles where they are. A failure only means that the
// copies stay ordinary ones.
void pinHostArrays( const void* const* arrays, size_t bytes )
{
    if ( !g_exch.pin ) return;
    bool same = true;
    for ( int k = 0; k < 6; ++k ) same = same && ( arrays[k] == g_exch.seen[k] );
    if ( same ) return;
    // New arrays: lock them, unless the caller passes different ones time after time
    unpinHostArrays();
    for ( int k = 0; k < 6; ++k ) g_exch.seen[k] = arrays[k];
    if ( ++g_exch.moved > 8 ) {
        g_exch.pin = false;
        return;
    }
    for ( int k = 0; k < 6; ++k ) {
        if ( cudaHostRegister( const_cast<void*>( arrays[k] ), bytes, cudaHostRegisterDefault ) == cudaSuccess ) {
            g_exch.pinned[k] = arrays[k];
        } else {
            cudaGetLastError();
        }
    }
}

bool check( cudaError_t err, const char* what )
{
    if ( err == cudaSuccess ) return true;
    fprintf( stderr, "MagTense CUDA exchange: %s failed: %s\n", what, cudaGetErrorString(err) );
    return false;
}

// One thread per row; a row of the exchange operator holds the cell and its neighbours, i.e. 7
// entries on a uniform grid and a few tens on an unstructured mesh, so a row is short enough that
// one thread is enough to keep the memory system busy.
__global__ void exchangeCsr3( int n, const int* __restrict__ rowptr, const int* __restrict__ cols,
                              const double* __restrict__ vals, const double* __restrict__ M,
                              double* __restrict__ H )
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if ( i >= n ) return;
    double hx = 0.0, hy = 0.0, hz = 0.0;
    const int k_end = rowptr[i+1];
    for ( int k = rowptr[i]; k < k_end; ++k ) {
        const int c = cols[k];
        const double v = vals[k];
        hx += v * M[c];
        hy += v * M[n + c];
        hz += v * M[2*(size_t)n + c];
    }
    H[i] = hx;
    H[n + i] = hy;
    H[2*(size_t)n + i] = hz;
}

// The same product from the row dictionary: cell i uses distinct row token[i], whose entries are
// column offsets from i. The entries keep the order they have in the CSR row.
__global__ void exchangeDict3( int n, int stride, const unsigned short* __restrict__ token,
                               const int* __restrict__ plen, const int* __restrict__ poff,
                               const double* __restrict__ pval, const double* __restrict__ M,
                               double* __restrict__ H )
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if ( i >= n ) return;
    const int p = token[i];
    const int* off = poff + (size_t)p * stride;
    const double* val = pval + (size_t)p * stride;
    const int len = plen[p];
    double hx = 0.0, hy = 0.0, hz = 0.0;
    for ( int k = 0; k < len; ++k ) {
        const int c = i + off[k];
        const double v = val[k];
        hx += v * M[c];
        hy += v * M[n + c];
        hz += v * M[2*(size_t)n + c];
    }
    H[i] = hx;
    H[n + i] = hy;
    H[2*(size_t)n + i] = hz;
}

// The dictionary product for rows row0 .. row0+rows-1 only. M holds the cells col0 .. col0+used-1
// of each component in three segments of mlen, H the rows of each component in three segments of
// hlen.
__global__ void exchangeDictWindow3( int rows, int row0, int col0, int mlen, int hlen, int stride,
                                     const unsigned short* __restrict__ token, const int* __restrict__ plen,
                                     const int* __restrict__ poff, const double* __restrict__ pval,
                                     const double* __restrict__ M, double* __restrict__ H )
{
    const int r = blockIdx.x * blockDim.x + threadIdx.x;
    if ( r >= rows ) return;
    const int i = row0 + r;
    const int p = token[i];
    const int* off = poff + (size_t)p * stride;
    const double* val = pval + (size_t)p * stride;
    const int len = plen[p];
    double hx = 0.0, hy = 0.0, hz = 0.0;
    for ( int k = 0; k < len; ++k ) {
        const int c = i + off[k] - col0;
        const double v = val[k];
        hx += v * M[c];
        hy += v * M[mlen + c];
        hz += v * M[2*(size_t)mlen + c];
    }
    H[r] = hx;
    H[hlen + r] = hy;
    H[2*(size_t)hlen + r] = hz;
}

// The distinct rows of a CSR operator. Returns false when there are too many of them, or the rows
// are too long, for the dictionary to pay off; the vectors are then meaningless.
bool buildRowDictionary( int n, const int* rowptr, const int* cols, const double* vals,
                         std::vector<unsigned short>& token, std::vector<int>& plen,
                         std::vector<int>& poff, std::vector<double>& pval, int& stride )
{
    const int maxPatterns = 65536;  // two-byte tokens
    const int maxStride = 64;
    stride = 0;
    for ( int i = 0; i < n; ++i ) {
        const int len = rowptr[i+1] - rowptr[i];
        if ( len > stride ) stride = len;
    }
    if ( n < 1 || stride < 1 || stride > maxStride ) return false;

    token.resize( n );
    plen.clear();
    poff.clear();
    pval.clear();
    // Rows are compared exactly: the hash only selects the candidates
    std::unordered_map<uint64_t, std::vector<int>> byHash;
    std::vector<int> off( stride );
    for ( int i = 0; i < n; ++i ) {
        const int begin = rowptr[i];
        const int len = rowptr[i+1] - begin;
        uint64_t h = 1469598103934665603ULL ^ (uint64_t)len;
        for ( int k = 0; k < len; ++k ) {
            off[k] = cols[begin + k] - i;
            uint64_t bits;
            memcpy( &bits, &vals[begin + k], sizeof(bits) );
            h = ( h ^ (uint64_t)(uint32_t)off[k] ) * 1099511628211ULL;
            h = ( h ^ bits ) * 1099511628211ULL;
        }
        std::vector<int>& candidates = byHash[h];
        int found = -1;
        for ( int p : candidates ) {
            if ( plen[p] != len ) continue;
            if ( memcmp( &poff[(size_t)p * stride], off.data(), len * sizeof(int) ) == 0
                 && memcmp( &pval[(size_t)p * stride], &vals[begin], len * sizeof(double) ) == 0 ) {
                found = p;
                break;
            }
        }
        if ( found < 0 ) {
            found = (int)plen.size();
            if ( found >= maxPatterns ) return false;
            plen.push_back( len );
            poff.resize( poff.size() + stride, 0 );
            pval.resize( pval.size() + stride, 0.0 );
            memcpy( &poff[(size_t)found * stride], off.data(), len * sizeof(int) );
            memcpy( &pval[(size_t)found * stride], &vals[begin], len * sizeof(double) );
            candidates.push_back( found );
        }
        token[i] = (unsigned short)found;
    }
    // The dictionary has to be much smaller than the rows it replaces
    return (size_t)plen.size() * 16 <= (size_t)n;
}

// H += A_dmi * M, one thread per row of the 3n x 3n operator
__global__ void dmiCsrAdd( int n3, const int* __restrict__ rowptr, const int* __restrict__ cols,
                           const double* __restrict__ vals, const double* __restrict__ M,
                           double* __restrict__ H )
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if ( i >= n3 ) return;
    double h = 0.0;
    const int k_end = rowptr[i+1];
    for ( int k = rowptr[i]; k < k_end; ++k ) h += vals[k] * M[cols[k]];
    H[i] += h;
}

} // namespace

extern "C" {

void cu_exchange_destroy()
{
    if ( g_exch.stream ) cudaStreamSynchronize( g_exch.stream );
    unpinHostArrays();
    if ( g_exch.timing && g_exch.calls > 0 ) {
        const double ms = 1000.0 / (double)g_exch.calls;
        fprintf( stderr, "MagTense CUDA exchange: %lld evaluations, per evaluation %.2f ms to the GPU, %.2f ms product, %.2f ms back\n",
                 g_exch.calls, g_exch.tUp * ms, g_exch.tMul * ms, g_exch.tDown * ms );
    }
    cudaFree( g_exch.rowptr );
    cudaFree( g_exch.cols );
    cudaFree( g_exch.vals );
    cudaFree( g_exch.token );
    cudaFree( g_exch.plen );
    cudaFree( g_exch.poff );
    cudaFree( g_exch.pval );
    cudaFree( g_exch.M );
    cudaFree( g_exch.H );
    cudaFree( g_exch.drowptr );
    cudaFree( g_exch.dcols );
    cudaFree( g_exch.dvals );
    if ( g_exch.stream ) cudaStreamDestroy( g_exch.stream );
    g_exch = ExchangeGpu();
}

// Moves an operator to the device: the row dictionary (token, plen, poff, pval, stride) when
// `dictionary` is set, the CSR arrays otherwise. g_exch.n must be set. Returns 0 on success and
// -1 on a CUDA error, in which case nothing stays allocated.
static int uploadOperator( bool dictionary, const std::vector<unsigned short>& token, const std::vector<int>& plen,
                    const std::vector<int>& poff, const std::vector<double>& pval, int stride,
                    const int* rowptr, const int* cols, const double* vals )
{
    const size_t n3 = 3 * (size_t)g_exch.n;

    // Windows when the dictionary is used and the grid is larger than one window with its halo
    size_t mValues = n3, hValues = n3;
    if ( dictionary ) {
        long long window = 4194304;
        const char* w = getenv( "MAGTENSE_EXCHANGE_GPU_WINDOW" );
        if ( w ) window = atoll( w );
        int omin = 0, omax = 0;
        for ( size_t p = 0; p < plen.size(); ++p ) {
            for ( int k = 0; k < plen[p]; ++k ) {
                const int o = poff[p * stride + k];
                if ( o < omin ) omin = o;
                if ( o > omax ) omax = o;
            }
        }
        const long long wcols = window + (long long)omax - (long long)omin;
        if ( window > 0 && wcols < (long long)g_exch.n ) {
            g_exch.window = (int)window;
            g_exch.wcols = (int)wcols;
            g_exch.omin = omin;
            g_exch.omax = omax;
            mValues = 3 * (size_t)wcols;
            hValues = 3 * (size_t)window;
        }
    }

    bool ok = check( cudaStreamCreateWithFlags( &g_exch.stream, cudaStreamNonBlocking ), "cudaStreamCreate" )
        && check( cudaMalloc( &g_exch.M, mValues * sizeof(double) ), "cudaMalloc M" )
        && check( cudaMalloc( &g_exch.H, hValues * sizeof(double) ), "cudaMalloc H" );
    if ( ok && dictionary ) {
        g_exch.patterns = (int)plen.size();
        g_exch.stride = stride;
        ok = check( cudaMalloc( &g_exch.token, token.size() * sizeof(unsigned short) ), "cudaMalloc row index" )
            && check( cudaMalloc( &g_exch.plen, plen.size() * sizeof(int) ), "cudaMalloc row lengths" )
            && check( cudaMalloc( &g_exch.poff, poff.size() * sizeof(int) ), "cudaMalloc row offsets" )
            && check( cudaMalloc( &g_exch.pval, pval.size() * sizeof(double) ), "cudaMalloc row values" )
            && check( cudaMemcpy( g_exch.token, token.data(), token.size() * sizeof(unsigned short), cudaMemcpyHostToDevice ), "copy row index" )
            && check( cudaMemcpy( g_exch.plen, plen.data(), plen.size() * sizeof(int), cudaMemcpyHostToDevice ), "copy row lengths" )
            && check( cudaMemcpy( g_exch.poff, poff.data(), poff.size() * sizeof(int), cudaMemcpyHostToDevice ), "copy row offsets" )
            && check( cudaMemcpy( g_exch.pval, pval.data(), pval.size() * sizeof(double), cudaMemcpyHostToDevice ), "copy row values" );
    } else if ( ok ) {
        ok = check( cudaMalloc( &g_exch.rowptr, (g_exch.n + 1) * sizeof(int) ), "cudaMalloc rowptr" )
            && check( cudaMalloc( &g_exch.cols, g_exch.nnz * sizeof(int) ), "cudaMalloc cols" )
            && check( cudaMalloc( &g_exch.vals, g_exch.nnz * sizeof(double) ), "cudaMalloc vals" )
            && check( cudaMemcpy( g_exch.rowptr, rowptr, (g_exch.n + 1) * sizeof(int), cudaMemcpyHostToDevice ), "copy rowptr" )
            && check( cudaMemcpy( g_exch.cols, cols, g_exch.nnz * sizeof(int), cudaMemcpyHostToDevice ), "copy cols" )
            && check( cudaMemcpy( g_exch.vals, vals, g_exch.nnz * sizeof(double), cudaMemcpyHostToDevice ), "copy vals" );
    }
    if ( !ok ) {
        cu_exchange_destroy();
        return -1;
    }
    const char* env = getenv( "MAGTENSE_EXCHANGE_PIN" );
    g_exch.pin = !( env && strcmp( env, "0" ) == 0 );
    env = getenv( "MAGTENSE_EXCHANGE_TIMING" );
    g_exch.timing = ( env && strcmp( env, "1" ) == 0 );
    g_exch.ready = true;
    return 0;
}

// Uploads the exchange operator in zero-based three-array CSR form, with the row scaling already
// applied to the values. Returns 0 on success, 1 when disabled by MAGTENSE_EXCHANGE_GPU=0 and
// -1 on a CUDA error, in which case nothing stays allocated and the caller uses the CPU.
int cu_exchange_init( const int* n, const int* nnz, const int* rowptr, const int* cols, const double* vals )
{
    const char* env = getenv( "MAGTENSE_EXCHANGE_GPU" );
    if ( env && strcmp( env, "0" ) == 0 ) return 1;

    cu_exchange_destroy();
    g_exch.n = *n;
    g_exch.nnz = *nnz;

    // The row dictionary when the operator has few distinct rows, the CSR arrays otherwise
    std::vector<unsigned short> token;
    std::vector<int> plen, poff;
    std::vector<double> pval;
    int stride = 0;
    const char* csr = getenv( "MAGTENSE_EXCHANGE_GPU_CSR" );
    const bool dictionary = !( csr && strcmp( csr, "1" ) == 0 )
        && buildRowDictionary( g_exch.n, rowptr, cols, vals, token, plen, poff, pval, stride );
    return uploadOperator( dictionary, token, plen, poff, pval, stride, rowptr, cols, vals );
}

// Direct construction of the row dictionary, for an operator whose rows the caller can produce
// a block at a time. cu_exchange_dict_begin( n cells, stride = the most entries of a row )
// starts it and returns 0, or 1 when the dictionary is not to be used (MAGTENSE_EXCHANGE_GPU=0
// or MAGTENSE_EXCHANGE_GPU_CSR=1): the caller then builds the operator the ordinary way.
int cu_exchange_dict_begin( const int* n, const int* stride )
{
    const char* env = getenv( "MAGTENSE_EXCHANGE_GPU" );
    if ( env && strcmp( env, "0" ) == 0 ) return 1;
    env = getenv( "MAGTENSE_EXCHANGE_GPU_CSR" );
    if ( env && strcmp( env, "1" ) == 0 ) return 1;
    if ( *n < 1 || *stride < 1 || *stride > 64 ) return 1;

    cu_exchange_destroy();
    g_build = DictionaryBuild();
    g_build.n = *n;
    g_build.stride = *stride;
    g_build.token.resize( *n );
    g_build.active = true;
    return 0;
}

// Rows first .. first+count-1 (zero-based): len entries each, with their column offsets from
// the row's own cell and their values (row scaling applied) in blocks of stride per row, in the
// order the kernel is to sum them. Returns 0, or -1 when the operator has too many distinct
// rows for the dictionary; the build is then abandoned.
int cu_exchange_dict_rows( const int* first, const int* count, const int* len, const int* off, const double* val )
{
    if ( !g_build.active || *first < 0 || *count < 0 || (long long)*first + *count > g_build.n ) return -1;
    const int stride = g_build.stride;
    for ( int r = 0; r < *count; ++r ) {
        const int n = len[r];
        if ( n < 0 || n > stride ) {
            g_build = DictionaryBuild();
            return -1;
        }
        const int* o = off + (size_t)r * stride;
        const double* v = val + (size_t)r * stride;
        uint64_t h = 1469598103934665603ULL ^ (uint64_t)n;
        for ( int k = 0; k < n; ++k ) {
            uint64_t bits;
            memcpy( &bits, &v[k], sizeof(bits) );
            h = ( h ^ (uint64_t)(uint32_t)o[k] ) * 1099511628211ULL;
            h = ( h ^ bits ) * 1099511628211ULL;
        }
        std::vector<int>& candidates = g_build.byHash[h];
        int found = -1;
        for ( int p : candidates ) {
            if ( g_build.plen[p] != n ) continue;
            if ( memcmp( &g_build.poff[(size_t)p * stride], o, n * sizeof(int) ) == 0
                 && memcmp( &g_build.pval[(size_t)p * stride], v, n * sizeof(double) ) == 0 ) {
                found = p;
                break;
            }
        }
        if ( found < 0 ) {
            found = (int)g_build.plen.size();
            if ( found >= 65536 ) {
                g_build = DictionaryBuild();
                return -1;
            }
            g_build.plen.push_back( n );
            g_build.poff.resize( g_build.poff.size() + stride, 0 );
            g_build.pval.resize( g_build.pval.size() + stride, 0.0 );
            memcpy( &g_build.poff[(size_t)found * stride], o, n * sizeof(int) );
            memcpy( &g_build.pval[(size_t)found * stride], v, n * sizeof(double) );
            candidates.push_back( found );
        }
        g_build.token[(size_t)*first + r] = (unsigned short)found;
        g_build.entries += n;
    }
    return 0;
}

// Ends the direct construction and moves the dictionary to the device. entries receives the
// number of entries of the operator. Returns 0 on success and -1 when the dictionary does not
// pay off or on a CUDA error; nothing stays allocated then.
int cu_exchange_dict_finish( double* entries )
{
    *entries = (double)g_build.entries;
    if ( !g_build.active ) return -1;
    DictionaryBuild build;
    std::swap( build, g_build );
    // The dictionary has to be much smaller than the rows it replaces
    if ( build.plen.size() * 16 > (size_t)build.n ) return -1;
    g_exch.n = build.n;
    g_exch.nnz = 0;
    return uploadOperator( true, build.token, build.plen, build.poff, build.pval, build.stride,
                           nullptr, nullptr, nullptr );
}

// The number of distinct rows the exchange operator is stored as on the GPU, 0 for the CSR form
int cu_exchange_patterns()
{
    return g_exch.ready ? g_exch.patterns : 0;
}

// Uploads the DMI operator (3n x 3n on [mx; my; mz], zero-based three-array CSR, row scaling
// applied) next to an exchange operator that is already on the GPU. Returns 0 on success and -1
// otherwise; the exchange operator stays as it is in both cases, and the caller then adds the DMI
// field on the CPU.
int cu_exchange_dmi_init( const int* n3, const int* nnz, const int* rowptr, const int* cols, const double* vals )
{
    if ( !g_exch.ready || *n3 != 3 * g_exch.n ) return -1;
    g_exch.dmi = false;
    if ( g_exch.window > 0 ) {
        // The DMI product needs all of m and of the field on the device
        double *M = nullptr, *H = nullptr;
        const size_t full = 3 * (size_t)g_exch.n * sizeof(double);
        if ( !check( cudaMalloc( &M, full ), "cudaMalloc M" ) || !check( cudaMalloc( &H, full ), "cudaMalloc H" ) ) {
            cudaFree( M );
            cudaFree( H );
            return -1;
        }
        cudaStreamSynchronize( g_exch.stream );
        cudaFree( g_exch.M );
        cudaFree( g_exch.H );
        g_exch.M = M;
        g_exch.H = H;
        g_exch.window = 0;
    }
    cudaFree( g_exch.drowptr );
    cudaFree( g_exch.dcols );
    cudaFree( g_exch.dvals );
    g_exch.drowptr = nullptr;
    g_exch.dcols = nullptr;
    g_exch.dvals = nullptr;
    g_exch.dnnz = *nnz;
    bool ok = check( cudaMalloc( &g_exch.drowptr, (*n3 + 1) * sizeof(int) ), "cudaMalloc DMI rowptr" )
        && check( cudaMalloc( &g_exch.dcols, g_exch.dnnz * sizeof(int) ), "cudaMalloc DMI cols" )
        && check( cudaMalloc( &g_exch.dvals, g_exch.dnnz * sizeof(double) ), "cudaMalloc DMI vals" )
        && check( cudaMemcpy( g_exch.drowptr, rowptr, (*n3 + 1) * sizeof(int), cudaMemcpyHostToDevice ), "copy DMI rowptr" )
        && check( cudaMemcpy( g_exch.dcols, cols, g_exch.dnnz * sizeof(int), cudaMemcpyHostToDevice ), "copy DMI cols" )
        && check( cudaMemcpy( g_exch.dvals, vals, g_exch.dnnz * sizeof(double), cudaMemcpyHostToDevice ), "copy DMI vals" );
    if ( !ok ) {
        cudaFree( g_exch.drowptr );
        cudaFree( g_exch.dcols );
        cudaFree( g_exch.dvals );
        g_exch.drowptr = nullptr;
        g_exch.dcols = nullptr;
        g_exch.dvals = nullptr;
        return -1;
    }
    g_exch.dmi = true;
    return 0;
}

// H = diag(s) * A_exch * M for the three components, plus the DMI field when its operator has
// been uploaded. Returns 0 on success and -1 on a CUDA error.
int cu_exchange_apply( const double* Mx, const double* My, const double* Mz, double* Hx, double* Hy, double* Hz )
{
    if ( !g_exch.ready ) return -1;
    const int n = g_exch.n;
    const size_t bytes = (size_t)n * sizeof(double);
    cudaStream_t s = g_exch.stream;
    const int block = 256;
    const void* arrays[6] = { Mx, My, Mz, Hx, Hy, Hz };
    pinHostArrays( arrays, bytes );
    if ( g_exch.window > 0 ) {
        const long long W = g_exch.window;
        const size_t mlen = (size_t)g_exch.wcols, hlen = (size_t)g_exch.window;
        for ( long long r0 = 0; r0 < n; r0 += W ) {
            const long long rows = ( n - r0 < W ) ? n - r0 : W;
            long long c0 = r0 + g_exch.omin, c1 = r0 + rows + g_exch.omax;
            if ( c0 < 0 ) c0 = 0;
            if ( c1 > n ) c1 = n;
            const size_t mbytes = (size_t)( c1 - c0 ) * sizeof(double), hbytes = (size_t)rows * sizeof(double);
            cudaMemcpyAsync( g_exch.M,            Mx + c0, mbytes, cudaMemcpyHostToDevice, s );
            cudaMemcpyAsync( g_exch.M + mlen,     My + c0, mbytes, cudaMemcpyHostToDevice, s );
            cudaMemcpyAsync( g_exch.M + 2 * mlen, Mz + c0, mbytes, cudaMemcpyHostToDevice, s );
            exchangeDictWindow3<<< (unsigned)( ( rows + block - 1 ) / block ), block, 0, s >>>(
                (int)rows, (int)r0, (int)c0, (int)mlen, (int)hlen, g_exch.stride, g_exch.token, g_exch.plen,
                g_exch.poff, g_exch.pval, g_exch.M, g_exch.H );
            if ( !check( cudaGetLastError(), "exchange kernel launch" ) ) return -1;
            cudaMemcpyAsync( Hx + r0, g_exch.H,            hbytes, cudaMemcpyDeviceToHost, s );
            cudaMemcpyAsync( Hy + r0, g_exch.H + hlen,     hbytes, cudaMemcpyDeviceToHost, s );
            cudaMemcpyAsync( Hz + r0, g_exch.H + 2 * hlen, hbytes, cudaMemcpyDeviceToHost, s );
        }
        return check( cudaStreamSynchronize( s ), "exchange product" ) ? 0 : -1;
    }
    const bool timing = g_exch.timing;
    double t0 = 0.0, t1 = 0.0, t2 = 0.0;
    if ( timing ) t0 = now();
    cudaMemcpyAsync( g_exch.M,                 Mx, bytes, cudaMemcpyHostToDevice, s );
    cudaMemcpyAsync( g_exch.M + n,             My, bytes, cudaMemcpyHostToDevice, s );
    cudaMemcpyAsync( g_exch.M + 2 * (size_t)n, Mz, bytes, cudaMemcpyHostToDevice, s );
    if ( timing ) {
        cudaStreamSynchronize( s );
        t1 = now();
    }
    if ( g_exch.patterns > 0 ) {
        exchangeDict3<<< (n + block - 1) / block, block, 0, s >>>( n, g_exch.stride, g_exch.token, g_exch.plen, g_exch.poff,
                                                                   g_exch.pval, g_exch.M, g_exch.H );
    } else {
        exchangeCsr3<<< (n + block - 1) / block, block, 0, s >>>( n, g_exch.rowptr, g_exch.cols, g_exch.vals, g_exch.M, g_exch.H );
    }
    // A launch failure (e.g. no kernel image for the device) is reported here and not by the
    // synchronization below
    if ( !check( cudaGetLastError(), "exchange kernel launch" ) ) return -1;
    if ( g_exch.dmi ) {
        dmiCsrAdd<<< (3 * n + block - 1) / block, block, 0, s >>>( 3 * n, g_exch.drowptr, g_exch.dcols, g_exch.dvals,
                                                                   g_exch.M, g_exch.H );
        if ( !check( cudaGetLastError(), "DMI kernel launch" ) ) return -1;
    }
    if ( timing ) {
        cudaStreamSynchronize( s );
        t2 = now();
    }
    cudaMemcpyAsync( Hx, g_exch.H,         bytes, cudaMemcpyDeviceToHost, s );
    cudaMemcpyAsync( Hy, g_exch.H + n,     bytes, cudaMemcpyDeviceToHost, s );
    cudaMemcpyAsync( Hz, g_exch.H + 2 * (size_t)n, bytes, cudaMemcpyDeviceToHost, s );
    const bool done = check( cudaStreamSynchronize( s ), "exchange product" );
    if ( timing ) {
        g_exch.calls++;
        g_exch.tUp += t1 - t0;
        g_exch.tMul += t2 - t1;
        g_exch.tDown += now() - t2;
    }
    return done ? 0 : -1;
}

}
