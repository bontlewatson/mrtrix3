/* Copyright (c) 2008-2026 the MRtrix3 contributors.
 *
 * This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/.
 *
 * Covered Software is provided under this License on an "as is"
 * basis, without warranty of any kind, either expressed, implied, or
 * statutory, including, without limitation, warranties that the
 * Covered Software is free of defects, merchantable, fit for a
 * particular purpose or non-infringing.
 * See the Mozilla Public License v. 2.0 for more details.
 *
 * For more details, see http://www.mrtrix.org/.
 */

#include "eigen_plugins/eigen_plugins.h"
#include <Eigen/Dense>
#include <filesystem>

#include "adapter/reslice.h"
#include "command.h"
#include "dwi/directions/validate.h"
#include "dwi/gradient.h"
#include "dwi/gradient_nonlinearity.h"
#include "dwi/shells.h"
#include "file/matrix.h"
#include "header.h"
#include "image.h"
#include "image_helpers.h"
#include "math/SH.h"
#include "math/ZSH.h"
#include "math/constrained_least_squares.h"
#include "math/rng.h"
#include "math/sphere.h"
#include "types.h"
#include <algorithm>
#include <unsupported/Eigen/NonLinearOptimization>

using namespace MR;
using namespace App;

// clang-format off
void usage() {

  AUTHOR = "Robert E. Smith (robert.smith@florey.edu.au)"
           " and J-Donald Tournier (jdtournier@gmail.com)";

  SYNOPSIS = "Estimate response function coefficients"
             " based on the DWI signal in single-fibre voxels";

  DESCRIPTION
   + "This command uses the image data from all selected single-fibre voxels concurrently, "
     "rather than simply averaging their individual spherical harmonic coefficients."
     " It also ensures that the response function is non-negative,"
     " and monotonic"
     " (i.e. its amplitude must increase from the fibre direction out to the orthogonal plane)."

   + "If multi-shell data are provided,"
     " and one or more b-value shells are not explicitly requested,"
     " the command will generate a response function for every b-value shell"
     " (including b=0 if present).";


  ARGUMENTS
    + Argument ("amps", "the amplitudes image").type_image_in()
    + Argument ("mask", "the mask containing the voxels from which to estimate the response function").type_image_in()
    + Argument ("directions", "a 4D image containing the estimated fibre directions").type_image_in()
    + Argument ("response", "the output zonal spherical harmonic coefficients or stretched exponential model paramters (for se case)").type_file_out();

  OPTIONS
    + Option ("isotropic", "estimate an isotropic response function (lmax=0 for all shells)")

    + Option ("noconstraint", "disable the non-negativity and monotonicity constraints")

    + Option ("directions", "provide an external text file"
                            " containing the directions along which the amplitudes are sampled")
      + Argument("path").type_file_in()

    + Option ("stretched_exp", "implement stretched exponential model to estimate the response function")
    
    // option for gradient nonlinearity correction (GNC) scheme
    + Option("grad_nonlin_corr",
             "apply a gradient nonlinearity correction for stretched exponentialresponse estimation")
      + Argument("grad_dev").type_image_in()
    
    + Option("noise", "apply a rician bias correction for response estimation using noise map provided")
      + Argument ("noise_map").type_image_in()

    + DWI::ShellsOption

    + Option ("lmax", "specify the maximum harmonic degree of the response function to estimate"
                      " (can be a comma-separated list for multi-shell data)")
      + Argument ("values").type_sequence_int();

  REFERENCES
    + "Smith, R. E.; Dhollander, T. & Connelly, A. " // Internal
      "Constrained linear least squares estimation of anisotropic response function for spherical deconvolution. "
      "ISMRM Workshop on Breaking the Barriers of Diffusion MRI, 23.";
}
// clang-format on

Eigen::Matrix<default_type, 3, 3> gen_rotation_matrix(const Eigen::Vector3d &dir) {
  static Math::RNG::Normal<default_type> rng;
  // Generates a matrix that will rotate a unit vector into a new frame of reference,
  //   where the peak direction of the FOD is aligned in Z (3rd dimension)
  // Previously this was done using the tensor eigenvectors
  // Here the other two axes are determined at random (but both are orthogonal to the FOD peak direction)
  Eigen::Matrix<default_type, 3, 3> R;
  R(2, 0) = dir[0];
  R(2, 1) = dir[1];
  R(2, 2) = dir[2];
  Eigen::Vector3d vec2(rng(), rng(), rng());
  vec2 = dir.cross(vec2);
  vec2.normalize();
  R(0, 0) = vec2[0];
  R(0, 1) = vec2[1];
  R(0, 2) = vec2[2];
  Eigen::Vector3d vec3 = dir.cross(vec2);
  vec3.normalize();
  R(1, 0) = vec3[0];
  R(1, 1) = vec3[1];
  R(1, 2) = vec3[2];
  return R;
}

std::vector<size_t> all_volumes(const size_t num) {
  std::vector<size_t> result(num);
  for (size_t i = 0; i != num; ++i)
    result[i] = i;
  return result;
}

// generate the azimuthal directions matrix:
Eigen::MatrixXd get_rotated_dirs_azin(const Eigen::MatrixXd &dirs, Image<float> &dir_image) {
  Eigen::Vector3d fibre_dir;
  for (dir_image.index(3) = 0; dir_image.index(3) != 3; ++dir_image.index(3))
    fibre_dir[dir_image.index(3)] = dir_image.value();
  fibre_dir.normalize();

  auto R = gen_rotation_matrix(fibre_dir);
  Eigen::Matrix<default_type, Eigen::Dynamic, 3> rotated_dirs_cartesian(dirs.rows(), 3);
  rotated_dirs_cartesian.transpose() = R * dirs.transpose();

  Eigen::MatrixXd rotated_dirs_azin = Math::Sphere::cartesian2spherical(rotated_dirs_cartesian);

  for (ssize_t i = 0; i != rotated_dirs_azin.rows(); ++i) {
    if (rotated_dirs_azin(i, 1) > Math::pi_2) {
      if (rotated_dirs_azin(i, 0) > Math::pi)
        rotated_dirs_azin(i, 0) -= Math::pi;
      else
        rotated_dirs_azin(i, 0) += Math::pi;
      rotated_dirs_azin(i, 1) = Math::pi - rotated_dirs_azin(i, 1);
    }
  }

  return rotated_dirs_azin;
}

// signal approximation accounting for Rician Noise
inline double add_noise_bias(double clean, double noise_std) {
  constexpr double rp = 2.25;
  // for the case of no noise estimation made
  if (noise_std <= 0.0)
    return std::abs(clean);
  // ensure non=zero signals
  double t = std::pow(std::abs(clean) / noise_std, rp);
  return noise_std * std::pow(t + 1.65, 1.0 / rp);
}

// *****************************************************************************
//                            Standard MSMT Implementation
// *****************************************************************************

class Accumulator {
public:
  class Shared {
  public:
    Shared(int lmax, const std::vector<size_t> &volumes, const Eigen::MatrixXd &dirs)
        : lmax(lmax),
          dirs(dirs),
          volumes(volumes),
          M(Eigen::MatrixXd::Zero(Math::ZSH::NforL(lmax), Math::ZSH::NforL(lmax))),
          b(Eigen::VectorXd::Zero(M.rows())),
          count(0) {}

    const int lmax;
    const Eigen::MatrixXd &dirs;
    const std::vector<size_t> &volumes;
    Eigen::MatrixXd M;
    Eigen::VectorXd b;
    size_t count;
  };

  Accumulator(Shared &shared)
      : S(shared), amplitudes(S.volumes.size()), b(S.b), M(S.M), count(0), rotated_dirs_cartesian(S.dirs.rows(), 3) {}

  ~Accumulator() {
    // accumulate results from all threads:
    S.M += M;
    S.b += b;
    S.count += count;
  }

  void operator()(Image<float> &amp_image, Image<float> &dir_image, Image<bool> &mask) {
    if (mask.value()) {
      ++count;

      auto rotated_dirs_azin = get_rotated_dirs_azin(S.dirs, dir_image);

      // Generate the ZSH -> amplitude transform
      transform = Math::ZSH::init_amp_transform<default_type>(rotated_dirs_azin.col(1), S.lmax);

      // Grab the image data
      for (size_t i = 0; i != S.volumes.size(); ++i) {
        amp_image.index(3) = S.volumes[i];
        amplitudes[i] = amp_image.value();
      }

      // accumulate results:
      b += transform.transpose() * amplitudes;
      M.selfadjointView<Eigen::Lower>().rankUpdate(transform.transpose());
    }
  }

protected:
  Shared &S;
  Eigen::VectorXd b, amplitudes;
  Eigen::MatrixXd M, transform;
  size_t count;
  Eigen::Matrix<default_type, Eigen::Dynamic, 3> rotated_dirs_cartesian;
};

// *****************************************************************************
//                               SE implementation
// *****************************************************************************

class SE_Accumulator {
public:
  class SE_Shared {
  public:
    SE_Shared(uint32_t max_lmax,
              const Eigen::MatrixXd &dwi_scheme,
              const Header &dwi_header,
              const Image<float> grad_dev,
              const Image<float> noise_map)
        : lmax(max_lmax),
          dwi_header(dwi_header),
          dirs(dwi_scheme.leftCols(3)),
          pervolume_bvalues(dwi_scheme.col(3)),
          grad(dwi_scheme),
          grad_dev(grad_dev),
          noise_map(noise_map),
          count(0) {}

    const int lmax;
    const Header dwi_header;
    const Eigen::MatrixXd dirs;
    const Eigen::MatrixXd grad;
    const Eigen::VectorXd pervolume_bvalues; // from the gradient table
    size_t count;
    // variables supplied to LM algo
    Eigen::VectorXd amplitudes, bvalues, cos_inclination, sin_inclination, pervoxel_noise;
    const Image<float> grad_dev;
    const Image<float> noise_map;
  };

  SE_Accumulator(SE_Shared &shared) : S(shared), count(0), rotated_dirs_cartesian(S.dirs.rows(), 3) {}

  ~SE_Accumulator() {
    // accumulate results from all threads:
    append(S.amplitudes, amplitudes);
    append(S.sin_inclination, sin_inclination);
    append(S.cos_inclination, cos_inclination);
    append(S.bvalues, bvals);
    append(S.pervoxel_noise, pervoxel_noise);
    S.count += count;
  }

  void operator()(Image<float> &amp_image, Image<float> &dir_image, Image<bool> &mask) {
    if (mask.value()) {
      ++count;

      // determine if gradient nonlinearity correction (GNC) is implmented or not
      Eigen::Vector3i voxelPosition(amp_image.index(0), amp_image.index(1), amp_image.index(2));

      corrected_grad.conservativeResize(S.grad.rows(), S.grad.cols());
      if (S.grad_dev.valid()) {
        // use corrected gradient table (voxel-dependent)
        DWI::GradientNonLinearityCorrection gnc(S.grad_dev, S.dwi_header);
        // local (voxel) gradient coil tensor, L:
        Eigen::Matrix3d L_local;
        gnc.compute_L(L_local, voxelPosition);
        gnc.correct_grad(S.grad, corrected_grad, L_local);
      }

      // use the appropriate gradient directions:
      if (S.grad_dev.valid()) {
        // GNC case:
        rotated_dirs_azin = get_rotated_dirs_azin(corrected_grad.leftCols(3), dir_image);
      } else {
        // use directions from the gradient table:
        rotated_dirs_azin = get_rotated_dirs_azin(S.dirs, dir_image);
      }

      Image<float> noise_map_copy = S.noise_map;
      // if no rbc is performed, noise_std = 0
      double noise = 0.0;
      // create vector of spatially varying noise level (noise_std)
      if (S.noise_map.valid()) {
        assign_pos_of(amp_image, 0, 3).to(noise_map_copy);
        const double noise_estimate = static_cast<double>(noise_map_copy.value());
        // estimate the noise standard deviation from noise map
        noise = noise_estimate / add_noise_bias(0.0, 1.0);
      }
      // noise level for a voxel position shared across all volumes
      pervoxel_noise.push_back(noise);

      for (size_t i = 0; i != S.dirs.rows(); ++i) {
        amp_image.index(3) = i;
        amplitudes.push_back(amp_image.value());

        double inclination = rotated_dirs_azin(i, 1);
        sin_inclination.push_back(std::sin(inclination));
        cos_inclination.push_back(std::cos(inclination));

        // use the appropriate b-values:
        if (S.grad_dev.valid()) {
          bvals.push_back(corrected_grad(i, 3) / 1000.0);
        } else {
          bvals.push_back(S.pervolume_bvalues[i] / 1000.0);
        }
      }
    }
  }

protected:
  SE_Shared &S;
  size_t count;
  std::vector<double> amplitudes, bvals, cos_inclination, sin_inclination, pervoxel_noise;
  Eigen::Matrix<default_type, Eigen::Dynamic, 3> rotated_dirs_cartesian;
  Eigen::MatrixXd corrected_grad;
  Eigen::MatrixXd rotated_dirs_azin;

  void append(Eigen::VectorXd &shared, const std::vector<double> &accumulate) {
    if (accumulate.empty())
      return;
    const Eigen::Index s_length = shared.size();
    shared.conservativeResize(s_length + accumulate.size());
    for (Eigen::Index n = 0; n < accumulate.size(); ++n)
      shared[n + s_length] = accumulate[n];
  }
};

// stretched exponential functor for levenberg-marquardt algorithm
struct LMFunctor {
  const Eigen::VectorXd &signal;
  const Eigen::VectorXd &bval;
  const Eigen::VectorXd &sin_inclination;
  const Eigen::VectorXd &cos_inclination;
  const Eigen::VectorXd &noise_std;
  const int n;

  LMFunctor(const Eigen::VectorXd &s,
            const Eigen::VectorXd &b,
            const Eigen::VectorXd &sin_el,
            const Eigen::VectorXd &cos_el,
            const Eigen::VectorXd &noise_std,
            bool is_iso = false)
      // transform parameter space to base e (ensures strictly positive definite parameters)
      : signal(s), bval(b), sin_inclination(sin_el), cos_inclination(cos_el), noise_std(noise_std), n(is_iso ? 3 : 4) {}

  // number of data points
  int values() const { return signal.size(); }

  // deriative for the rician bias correction
  inline double deriv_noise(double estimate, double noise_std) const {
    if (noise_std <= 0)
      return 1.0;
    constexpr double rp = 2.25;
    double f_noise = std::abs(estimate) / noise_std;
    // d(biased_estimate)/d(estimate)
    double dfbiased_df = std::pow(f_noise, rp - 1.0) * std::pow(1.65 + std::pow(f_noise, rp), 1.0 / rp - 1.0);
    return dfbiased_df;
  }

  // compute residuals
  int operator()(const Eigen::VectorXd &x, Eigen::VectorXd &fvec) const {
    double estimate;
    if (!x.allFinite())
      VAR(x.transpose());

    // transform the parameters, use exponential base for the fit:
    double s0 = std::exp(x[0]);

    // sigmoid function for alpha (constrained to [0,1])
    double alpha = 1.0 / (1.0 + std::exp(-x[n - 1]));

    for (size_t i = 0; i < signal.size(); ++i) {
      if (n == 3) {
        double D = std::exp(x[1]);
        // x = [exp(s0), exp(Dapp), exp(alpha)]
        estimate = s0 * std::exp(-std::pow(bval[i] * D, alpha));
      } else {
        // // x = [exp(s0), exp(Dax), exp(Drad), exp(alpha)]
        if (bval[i] > 0.0) {
          const double cel = cos_inclination[i];
          const double sel = sin_inclination[i];
          double Dax = std::exp(x[1]);
          double Drad = std::exp(x[2]);
          const double diffusivity = Dax * (cel * cel) + Drad * (sel * sel);
          estimate = s0 * std::exp(-std::pow(bval[i] * diffusivity, alpha));
        } else
          estimate = s0;
      }
      fvec[i] = signal[i] - add_noise_bias(estimate, noise_std[i]);
    }
    return 0;
  }

  // compute jacobian of the residuals
  int df(const Eigen::VectorXd &x, Eigen::MatrixXd &fjac) const {
    // logarithmic parameterisation:
    double s0 = std::exp(x[0]);
    // double alpha = std::exp(x[n - 1]);
    double alpha = 1.0 / (1.0 + std::exp(-x[n - 1]));

    for (size_t i = 0; i < signal.size(); ++i) {
      const double b = bval[i];
      const double noise = noise_std[i];

      // Jtransformed = Joriginal * d(exp(s0),exp(Dax),exp(Drad),exp(alpha)) / d(s0,Dax,Drax,alpha)
      if (n == 3) {
        // j = [ df/ d(S0), df/d(D_app), df/d(alpha)], scale jacobian by der of the noise estimation
        double D = std::exp(x[1]);

        const double bD = b * D;
        const double exponent = std::exp(-std::pow(bD, alpha));
        const double estimate = s0 * exponent;
        // d(biased_estimate)/d(param) = d(biased_estimate)/d(estimate) * d(estimate)/d(param)

        if (b > 0.0) {
          const double dfbiased_df = deriv_noise(estimate, noise);
          fjac(i, 0) = -dfbiased_df * estimate;
          fjac(i, 1) = dfbiased_df * estimate * alpha * std::pow(bD, alpha);
          fjac(i, 2) = dfbiased_df * estimate * std::pow(bD, alpha) * std::log(bD) * alpha * (1.0 - alpha);
        } else {
          const double dfbiased_df = deriv_noise(s0, noise);
          fjac(i, 0) = -dfbiased_df * s0;
          fjac(i, 1) = fjac(i, 2) = 0.0;
        }

      } else {
        // j = [ df/ d(S0), df/d(D_ax), df/d(D_rad), df/d(alpha)], scale jacobian by der of the bias
        if (b > 0.0) {
          const double cel = cos_inclination[i];
          const double sel = sin_inclination[i];
          double Dax = std::exp(x[1]);
          double Drad = std::exp(x[2]);
          const double diffusivity = Dax * (cel * cel) + Drad * (sel * sel);
          const double bD = b * diffusivity;

          // d(biased_estimate)/d(param) = d(biased_estimate)/d(estimate) * d(estimate)/d(param)
          const double estimate = s0 * std::exp(-std::pow(bD, alpha));
          const double dfbiased_df = deriv_noise(estimate, noise);

          fjac(i, 0) = -dfbiased_df * estimate;
          fjac(i, 1) = dfbiased_df * alpha * estimate * std::pow(b, alpha) * std::pow(diffusivity, alpha - 1.0) *
                       (cel * cel) * Dax;
          fjac(i, 2) = dfbiased_df * alpha * estimate * std::pow(b, alpha) * std::pow(diffusivity, alpha - 1.0) *
                       (sel * sel) * Drad;
          fjac(i, 3) = dfbiased_df * estimate * std::pow(bD, alpha) * std::log(bD) * alpha * (1.0 - alpha);
        } else {
          const double dfbiased_df = deriv_noise(s0, noise);
          fjac(i, 0) = -dfbiased_df * s0;
          fjac(i, 1) = fjac(i, 2) = fjac(i, 3) = 0.0;
        }
      }
    }

    if (!fjac.allFinite()) {
      TRACE;
    }
    return 0;
  }
};

// *****************************************************************************
//                            main run() function
// *****************************************************************************

void run() {

  // Get directions from either selecting a b-value shell, or the header, or external file
  const std::filesystem::path amps_input_path{argument[0]};
  const std::filesystem::path mask_input_path{argument[1]};
  const std::filesystem::path directions_input_path{argument[2]};
  const std::filesystem::path response_output_path{argument[3]};

  auto header = Header::open(amps_input_path);

  // May be dealing with multiple shells
  std::vector<Eigen::MatrixXd> dirs_azin;
  std::vector<std::vector<size_t>> volumes;
  std::unique_ptr<DWI::Shells> shells;

  auto opt = get_options("directions");
  if (!opt.empty()) {
    auto dirs = File::Matrix::load_matrix(opt[0][0]);
    auto dv = DWI::Directions::validate(dirs, opt[0][0], false);
    if (dv.n_non_unit > 0) {
      WARN("Input directions file \"" + opt[0][0].as_text() + "\"" +                //
           " contains " + str(dv.n_non_unit) + " direction" +                       //
           (dv.n_non_unit > 1 ? "s that are" : " that is") + " not of unit norm;" + //
           " all directions will be interpreted agnostically of norm");             //
    }
    dirs_azin.push_back(Math::Sphere::as_spherical(dirs));
    volumes.push_back(all_volumes(dirs_azin.size()));
  } else {
    auto hit = header.keyval().find("directions");
    if (hit != header.keyval().end()) {
      std::vector<default_type> dir_vector;
      for (auto line : split_lines(hit->second)) {
        auto v = parse_floats(line);
        dir_vector.insert(dir_vector.end(), v.begin(), v.end());
      }
      Eigen::MatrixXd directions(dir_vector.size() / 2, 2);
      for (size_t i = 0; i < dir_vector.size(); i += 2) {
        directions(i / 2, 0) = dir_vector[i];
        directions(i / 2, 1) = dir_vector[i + 1];
      }
      dirs_azin.push_back(std::move(directions));
      volumes.push_back(all_volumes(dirs_azin.size()));
    } else {
      auto grad = DWI::get_DW_scheme(header);
      shells.reset(new DWI::Shells(grad));
      shells->select_shells(false, false, false);
      for (size_t i = 0; i != shells->count(); ++i) {
        volumes.push_back((*shells)[i].get_volumes());
        dirs_azin.push_back(DWI::gen_direction_matrix(grad, volumes.back()));
      }
    }
  }

  std::vector<uint32_t> lmax;
  uint32_t max_lmax = 0;
  opt = get_options("lmax");
  if (!get_options("isotropic").empty()) {
    for (size_t i = 0; i != dirs_azin.size(); ++i)
      lmax.push_back(0);
    max_lmax = 0;
  } else if (!opt.empty()) {
    lmax = MR::container_cast<decltype(lmax)>(opt[0][0].as_sequence_uint());
    if (lmax.size() != dirs_azin.size())
      throw Exception("Number of lmax\'s specified (" + str(lmax.size()) + ")" +                   //
                      " does not match number of b-value SHells (" + str(dirs_azin.size()) + ")"); //
    for (auto i : lmax) {
      if (i % 2)
        throw Exception("Values specified for lmax must be even");
      max_lmax = std::max(max_lmax, i);
    }
    if ((*shells)[0].is_bzero() && lmax.front()) {
      WARN("Non-zero lmax requested for " +
           ((*shells)[0].get_mean()
                ? "first shell (mean b=" + str((*shells)[0].get_mean()) + "), which MRtrix3 has classified as b=0;"
                : "b=0 shell;"));
      WARN("  unless intended, this is likely to fail, as b=0 contains no orientation contrast");
    }
  } else {
    // Auto-fill lmax
    // Because the amp->SH transform doesn't need to be applied per voxel,
    //   lmax is effectively unconstrained. Therefore generate response at
    //   lmax=10 regardless of number of input volumes.
    // - UNLESS it's b=0, in which case force lmax=0
    for (size_t i = 0; i != dirs_azin.size(); ++i) {
      if (!i && shells && shells->smallest().is_bzero())
        lmax.push_back(0);
      else
        lmax.push_back(10);
    }
    max_lmax = (shells && shells->smallest().is_bzero() && lmax.size() == 1) ? 0 : 10;
  }

  auto image = header.get_image<float>();
  auto mask = Image<bool>::open(mask_input_path);
  check_dimensions(image, mask, 0, 3);
  if (!(mask.ndim() == 3 || (mask.ndim() == 4 && mask.size(3) == 1)))
    throw Exception("input mask must be a 3D image");
  auto dir_image = Image<float>::open(directions_input_path);
  if (dir_image.ndim() < 4 || dir_image.size(3) < 3)
    throw Exception("input direction image \"" + directions_input_path.string() + "\"" + //
                    " does not have expected dimensions");                               //
  check_dimensions(image, dir_image, 0, 3);

  size_t num_voxels = 0;
  for (auto l = Loop(mask, 0, 3)(mask); l; ++l) {
    if (mask.value())
      ++num_voxels;
  }
  if (!num_voxels)
    throw Exception("input mask does not contain any voxels");

  const bool use_ols = !get_options("noconstraint").empty();

  // parse the se model option
  const bool use_se = !get_options("stretched_exp").empty();

  // gradient nonlinearity correction (GNC) scheme
  Image<float> grad_dev;
  opt = get_options("grad_nonlin_corr");
  if (!opt.empty()) {
    grad_dev = Image<float>::open(opt[0][0]);
    // check image dimensions are as expected
    if (grad_dev.ndim() != 4 || grad_dev.size(3) != 9)
      throw Exception(
          "The input gradient deviation image does not have expected dimensions. Expect a 4D image with 9 volumes.");
  }

  // rician bias correction:
  Image<float> noise_map;
  opt = get_options("noise");
  if (!opt.empty()) {
    Image<float> cmdl_noise_map = Image<float>::open(opt[0][0]);
    if (cmdl_noise_map.ndim() < 3)
      throw Exception("The input noise map image must have at least 3 dimensions.");

    Header noise_header(header);
    noise_header.ndim() = cmdl_noise_map.ndim();
    noise_map = Image<float>::scratch(noise_header);

    // regrid to ensure noise map has the same dimensions as DW data:
    Adapter::Reslice<Interp::Linear, Image<float>> reslicer(cmdl_noise_map, header);
    copy(reslicer, noise_map);
  }

  // response estimation for shell structure:
  if (!use_se) {
    // *****************************************************************************
    //                            Standard MSMT Implementation
    // *****************************************************************************

    CONSOLE(std::string("estimating response function using ") + (use_ols ? "ordinary" : "constrained") +
            " least-squares from " + str(num_voxels) + " voxels");

    Eigen::MatrixXd responses(dirs_azin.size(), Math::ZSH::NforL(max_lmax));

    for (size_t shell_index = 0; shell_index != dirs_azin.size(); ++shell_index) {

      // check the ZSH -> amplitude transform upfront:
      {
        auto transform = Math::ZSH::init_amp_transform<default_type>(dirs_azin[shell_index].col(1), lmax[shell_index]);
        if (!transform.allFinite()) {
          Exception e("Unable to construct A2SH transformation for shell b=" +
                      str(static_cast<ssize_t>(std::round((*shells)[shell_index].get_mean()))) + ";");
          e.push_back("  lmax (" + str(lmax[shell_index]) + ") may be too large for this shell");
          if (!shell_index && (*shells)[0].is_bzero())
            e.push_back("  (this appears to be a b=0 shell, and therefore lmax should be set to 0 for this shell)");
          throw e;
        }
      }

      auto dirs_cartesian = Math::Sphere::spherical2cartesian(dirs_azin[shell_index]);

      Accumulator::Shared shared(lmax[shell_index], volumes[shell_index], dirs_cartesian);
      ThreadedLoop(image, 0, 3).run(Accumulator(shared), image, dir_image, mask);

      Eigen::VectorXd rf;
      // Is this anything other than an isotropic response?

      if (!lmax[shell_index] || use_ols) {

        rf = shared.M.llt().solve(shared.b);

      } else {
        // Generate the constraint matrix
        // We are going to both constrain the amplitudes to be non-negative, and constrain the derivatives to be
        // non-negative
        const size_t num_angles_constraint = 90;
        Eigen::VectorXd els(num_angles_constraint + 1);
        for (size_t i = 0; i <= num_angles_constraint; ++i)
          els[i] = static_cast<default_type>(i) * Math::pi / 180.0;
        auto amp_transform = Math::ZSH::init_amp_transform<default_type>(els, lmax[shell_index]);
        auto deriv_transform = Math::ZSH::init_deriv_transform<default_type>(els, lmax[shell_index]);

        Eigen::MatrixXd constraints(amp_transform.rows() + deriv_transform.rows(), amp_transform.cols());
        constraints.block(0, 0, amp_transform.rows(), amp_transform.cols()) = amp_transform;
        constraints.block(amp_transform.rows(), 0, deriv_transform.rows(), deriv_transform.cols()) = deriv_transform;

        // Initialise the problem solver
        auto problem =
            Math::ICLS::Problem<default_type>(shared.M, constraints, Eigen::VectorXd(), 0, 1e-10, 1e-10, 0, 0.0, true);
        auto solver = Math::ICLS::Solver<default_type>(problem);

        // Estimate the solution
        const size_t niter = solver(rf, shared.b);
        INFO("constrained least-squares solver completed in " + str(niter) + " iterations");
      }

      CONSOLE("  b=" + str((*shells)[shell_index].get_mean(), 4) + ": [" + str(rf.transpose().cast<float>()) + "]");

      rf.conservativeResizeLike(Eigen::VectorXd::Zero(Math::ZSH::NforL(max_lmax)));
      responses.row(shell_index) = rf;
    }

    KeyValues keyvals;
    if (shells) {
      std::string line = str<int>((*shells)[0].get_mean());
      for (size_t i = 1; i != (*shells).count(); ++i)
        line += "," + str<int>((*shells)[i].get_mean());
      keyvals["Shells"] = line;
    }
    File::Matrix::save_matrix(responses, response_output_path, keyvals);

  } else if (use_se) {
    // *****************************************************************************
    //                               SE implementation
    // *****************************************************************************

    CONSOLE(std::string("estimating response function using the stretched exponential from ") + //
            str(num_voxels) + " voxels");                                                       //

    // response estimation for no shell structure (se):
    int nparam = (max_lmax == 0) ? 3 : 4;

    DEBUG("gathering signals in selected voxels...");

    SE_Accumulator::SE_Shared shared(max_lmax, DWI::get_DW_scheme(header), header, grad_dev, noise_map);

    ThreadedLoop(image, 0, 3).run(SE_Accumulator(shared), image, dir_image, mask);

    const int num_volumes = shared.dirs.rows();
    Eigen::VectorXd noise_std(num_voxels * num_volumes);
    if (shared.pervoxel_noise.size() != 0) {
      for (int i = 0; i < num_voxels; ++i) {
        for (size_t j = 0; j != num_volumes; ++j) {
          noise_std[i * num_volumes + j] = shared.pervoxel_noise[i];
        }
      }
    }

    assert(shared.amplitudes.size() == shared.bvalues.size() &&
           shared.amplitudes.size() == shared.sin_inclination.size() && shared.amplitudes.size() == noise_std.size());

    DEBUG("fitting parameters of stretched exponential model to signals...");

    // File::Matrix::save_vector(shared.amplitudes, "amplitudes.txt");
    const std::string response_stem = response_output_path.stem().string();
    const std::string tissue_name = response_stem.rfind("response_", 0) == 0 ? response_stem.substr(9) : response_stem;
    const auto noise_output_path =
        response_output_path.parent_path() / ("noise_" + tissue_name + response_output_path.extension().string());
    File::Matrix::save_vector(noise_std, noise_output_path);

    // levenberg-marquart solver:
    LMFunctor functor(
        shared.amplitudes, shared.bvalues, shared.sin_inclination, shared.cos_inclination, noise_std, nparam == 3);

    // initial guesses:
    Eigen::VectorXd responses(nparam);
    double s0 = 0.0;
    int N = 0;
    const float bzero_threshold = File::Config::get_float("BZeroThreshold", DWI::default_bzero_threshold) / 1000.0;
    for (int i = 0; i < shared.bvalues.size(); ++i) {
      if (shared.bvalues[i] <= bzero_threshold) {
        s0 += shared.amplitudes[i];
        N++;
      }
    }
    responses[0] = (N > 0) ? std::log(s0 / N) : std::log(shared.amplitudes.maxCoeff());

    if (nparam == 3) {
      responses[1] = std::log(2.0);
      responses[2] = std::log(0.7);
    } else {
      responses[1] = std::log(3.0);
      responses[2] = std::log(1.0);
      responses[3] = std::log(0.3);
    }

    // optimisation
    Eigen::LevenbergMarquardt<LMFunctor> lm(functor);
    Eigen::LevenbergMarquardtSpace::Status status = lm.minimize(responses);

    // status message of the levenberg-marquardt solver
    auto status_message = [](Eigen::LevenbergMarquardtSpace::Status status) -> std::string {
      switch (status) {
      case Eigen::LevenbergMarquardtSpace::NotStarted:
        return "LM solver has not started";
      case Eigen::LevenbergMarquardtSpace::Running:
        return "LM solver running...";
      case Eigen::LevenbergMarquardtSpace::ImproperInputParameters:
        return "Improper input parameters supplied";
      case Eigen::LevenbergMarquardtSpace::RelativeReductionTooSmall:
        return "Converged; Relative reduction too small";
      case Eigen::LevenbergMarquardtSpace::RelativeErrorTooSmall:
        return "Converged; Relative error too small ";
      case Eigen::LevenbergMarquardtSpace::RelativeErrorAndReductionTooSmall:
        return "Converged; Relative Error and reduction too small";
      case Eigen::LevenbergMarquardtSpace::CosinusTooSmall:
        return "Cosine of the gradient is too small";
      case Eigen::LevenbergMarquardtSpace::TooManyFunctionEvaluation:
        return "Terminated; Too many function evaluations";
      case Eigen::LevenbergMarquardtSpace::FtolTooSmall:
        return "Terminated; ftol too small";
      case Eigen::LevenbergMarquardtSpace::XtolTooSmall:
        return "Terminated: xtol too small";
      case Eigen::LevenbergMarquardtSpace::GtolTooSmall:
        return "Terminated: gtol too small";
      default:
        return "Status Unknown";
      }
    };

    DEBUG("status of LM solver: " + status_message(status));

    INFO("levenberg-marquardt solver completed in " + std::to_string(lm.iter) + " iterations");

    // convert the parameters back to the original space:
    for (int i = 0; i < responses.size() - 1; ++i) {
      responses[i] = std::exp(responses[i]);
    }
    responses[nparam - 1] = 1.0 / (1.0 + std::exp(-responses[nparam - 1]));

    // save se response file, i.e. 'SE ...'
    if (responses.size() == 3) {
      CONSOLE("SE model paramters [s0, Dapp, alpha]: [" + str(responses.transpose()) + "]");
    } else if (responses.size() == 4) {
      CONSOLE("SE model paramaters [s0, Dax, Drad, alpha]: [" + str(responses.transpose()) + "]");
    }

    std::ofstream file(response_output_path);
    if (!file.is_open())
      throw Exception("error writing to " + response_output_path.string());

    file << "SE";
    for (int i = 0; i < responses.size(); ++i)
      file << " " << responses[i];
    file << "\n";
  }
}