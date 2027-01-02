#ifndef MATRIX_UTIL_H_
#define MATRIX_UTIL_H_

// Parallel helpers for large square matrices of which one or both triangles are used.

#include <cstdint>
#include <algorithm>
#include <sys/mman.h>
#include <unistd.h>

// Ask for regular small pages (4 KB on x86-64) for a matrix of which only one triangle is used.
// The unused triangle then takes no memory, even if Linux uses 2-MB huge pages by default.
// Call this right after allocation. It is only a hint, so a failure is harmless.
template <typename Matrix> void use_small_pages(Matrix& mat)
{
	const std::uintptr_t page = sysconf(_SC_PAGESIZE);
	const std::uintptr_t start = (reinterpret_cast<std::uintptr_t>(mat.data()) + page - 1) / page * page;
	const std::uintptr_t end = reinterpret_cast<std::uintptr_t>(mat.data() + mat.size()) / page * page;
	if(end > start) madvise(reinterpret_cast<void*>(start), end - start, MADV_NOHUGEPAGE);
}

// Return the memory of a large matrix to the system with all threads, and make the matrix empty.
// Freeing it directly takes one thread a noticeable time. A failure of madvise() is harmless.
template <typename Matrix> void release_memory(Matrix& mat)
{
	const std::uintptr_t page = sysconf(_SC_PAGESIZE);
	const std::uintptr_t start = (reinterpret_cast<std::uintptr_t>(mat.data()) + page - 1) / page * page;
	const std::uintptr_t end = reinterpret_cast<std::uintptr_t>(mat.data() + mat.size()) / page * page;
	const std::uintptr_t step = 16384 * page;
	const long num_steps = end > start ? (end - start + step - 1) / step : 0;
	#pragma omp parallel for schedule(dynamic)
	for(long k=0; k<num_steps; ++k) {
		const std::uintptr_t pos = start + k*step;
		madvise(reinterpret_cast<void*>(pos), std::min(step, end - pos), MADV_DONTNEED);
	}
	mat.resize(0, 0);
}

// Set all elements, or only the lower triangle, to zero.
template <typename Matrix> void set_zero(Matrix& mat, const bool lower_only)
{
	#pragma omp parallel for schedule(static,64)
	for(int j=0; j<mat.cols(); ++j) {
		if(lower_only) mat.col(j).tail(mat.rows()-j).setZero();
		else mat.col(j).setZero();
	}
}

// lower(out) += lower(mat) * weight
inline void add_lower(Ref<MatrixXf> out, const Ref<const MatrixXf>& mat, const float weight)
{
	#pragma omp parallel for schedule(static,64)
	for(int j=0; j<mat.cols(); ++j) out.col(j).tail(mat.rows()-j) += mat.col(j).tail(mat.rows()-j) * weight;
}

// lower(mat) /= divisor
inline void divide_lower(Ref<MatrixXf> mat, const float divisor)
{
	#pragma omp parallel for schedule(static,64)
	for(int j=0; j<mat.cols(); ++j) mat.col(j).tail(mat.rows()-j) *= 1.0f/divisor;
}

/*
Fill one triangle of a square matrix from the other, tile by tile for cache efficiency:
  to_lower: strictly lower += transpose of strictly upper
  otherwise: strictly upper = transpose of strictly lower
Each tile is written by one thread, and the source triangle is only read.
*/
inline void mirror_triangle(Ref<MatrixXf> mat, const bool to_lower)
{
	const int n = mat.rows();
	const int tile = 128;
	#pragma omp parallel for schedule(dynamic)
	for(int j0=0; j0<n; j0+=tile) {
		const int nj = std::min(tile, n-j0);
		for(int j=j0; j<j0+nj; ++j) {
			for(int i=j+1; i<j0+nj; ++i) {
				if(to_lower) mat(i,j) += mat(j,i);
				else mat(j,i) = mat(i,j);
			}
		}
		for(int i0=j0+tile; i0<n; i0+=tile) {
			const int ni = std::min(tile, n-i0);
			if(to_lower) mat.block(i0,j0,ni,nj).noalias() += mat.block(j0,i0,nj,ni).transpose();
			else mat.block(j0,i0,nj,ni).noalias() = mat.block(i0,j0,ni,nj).transpose();
		}
	}
}

#endif // MATRIX_UTIL_H_
