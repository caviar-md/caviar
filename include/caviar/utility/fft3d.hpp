//========================================================================
// This file is part of the CAVIAR package, distributed under the GNU Lesser
// General Public License version 3.0 or later (see LICENSE).
//========================================================================

#pragma once

#include <cmath>
#include <complex>
#include <vector>

#ifdef CAVIAR_WITH_FFTW
#include <fftw3.h>
#endif

namespace caviar
{
  /**
   * In-place 3D complex FFT, unnormalized in both directions, on an array
   * stored as data[(ix * ny + iy) * nz + iz]. sign = -1 forward, +1 backward.
   *
   * The built-in transform is a radix-2 one (sizes must be powers of two).
   * With CAVIAR_WITH_FFTW the FFTW library is used instead. Note that FFTW is
   * GPL licensed, which affects how the resulting binary may be distributed.
   */
  inline void fft3d(std::vector<std::complex<double>> &data, int nx, int ny, int nz, int sign)
  {
#ifdef CAVIAR_WITH_FFTW
    auto *p = reinterpret_cast<fftw_complex *>(data.data());
    fftw_plan plan = fftw_plan_dft_3d(nx, ny, nz, p, p, sign, FFTW_ESTIMATE);
    fftw_execute(plan);
    fftw_destroy_plan(plan);
#else
    const int n[3] = {nx, ny, nz};
    const int stride[3] = {ny * nz, nz, 1};
    const int total = nx * ny * nz;
    for (int d = 0; d < 3; ++d)
    {
      const int len = n[d];
      std::vector<std::complex<double>> w(len / 2);
      for (int k = 0; k < len / 2; ++k)
        w[k] = std::polar(1.0, sign * 2.0 * M_PI * k / len);
#ifdef CAVIAR_WITH_OPENMP
#pragma omp parallel for
#endif
      for (int line = 0; line < total / len; ++line)
      {
        std::vector<std::complex<double>> a(len);
        const int start = (line / stride[d]) * stride[d] * len + line % stride[d];
        for (int i = 0, j = 0; i < len; ++i) // bit-reversed copy
        {
          a[j] = data[start + i * stride[d]];
          int bit = len >> 1;
          for (; j & bit; bit >>= 1)
            j ^= bit;
          j |= bit;
        }
        for (int m = 2; m <= len; m <<= 1)
          for (int b = 0; b < len; b += m)
            for (int k = 0; k < m / 2; ++k)
            {
              const auto u = a[b + k];
              const auto x = a[b + k + m / 2], t = w[k * (len / m)];
              const std::complex<double> v(x.real() * t.real() - x.imag() * t.imag(),
                                           x.real() * t.imag() + x.imag() * t.real());
              a[b + k] = u + v;
              a[b + k + m / 2] = u - v;
            }
        for (int i = 0; i < len; ++i)
          data[start + i * stride[d]] = a[i];
      }
    }
#endif
  }
}
