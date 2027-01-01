#include "physics/engine/spectral_rt.h"
#include <algorithm>
#include <cmath>
#include <limits>

namespace tl::phys::srt {
namespace {
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
}

// ============================================================================
// 1. Measured spectral complex refractive index tables
// ============================================================================
// All tabulated numbers below are subsampled directly from the public
// refractiveindex.info database (polyanskiy/refractiveindex.info-database, CC0),
// except chlorophyll (derived from PhotochemCAD as documented at its table).
//
// WATER  liquid H2O at 25 C, 0.200 - 12.0 um:
//   D. J. Segelstein, "The complex refractive index of water", M.S. thesis,
//   University of Missouri-Kansas City (1981), extending G. M. Hale and
//   M. R. Querry, Appl. Opt. 12, 555-563 (1973).
// ICE    solid H2O at -7 C (266.15 K), 0.201 - 11.9 um:
//   S. G. Warren and R. E. Brandt, "Optical constants of ice from the ultraviolet
//   to the microwave: a revised compilation", J. Geophys. Res. 113, D14220 (2008).
// QUARTZ fused silica (SiO2), 0.21 - 14.0 um:
//   I. H. Malitson, J. Opt. Soc. Am. 55, 1205-1209 (1965) Sellmeier formula
//   (0.21 - 3.71 um, verified to 6.7 um; used for 0.21 - 1.50 um with k = 0);
//   J. Kischkat et al., Appl. Opt. 51, 6789-6798 (2012) sputtered SiO2 film IR
//   n,k table for 1.540 - 14.0 um (from refractiveindex.info/SiO2/Kischkat).
// AIR    standard dry air, 15 C, 101325 Pa, 0.2 - 14 um:
//   B. Edlen, Metrologia 2, 71-80 (1966) dispersion formula (k = 0; the
//   absorption in atmospheric windows is below 1e-9).
// IRON   room-temperature Fe, 0.199 - 12.5 um:
//   P. B. Johnson and R. W. Christy, Phys. Rev. B 9, 5056-5070 (1974) for
//   0.199 - 1.937 um; M. A. Ordal et al., Appl. Opt. 27, 1203-1209 (1988) IR.
// GOLD   room-temperature Au, 0.199 - 12.5 um:
//   P. B. Johnson and R. W. Christy, Phys. Rev. B 6, 4370-4379 (1972) for
//   0.199 - 1.937 um; M. A. Ordal et al., Appl. Opt. 26, 744-752 (1987) IR.
// ALUMINUM evaporated Al at 150 A/s, 0.150 - 12.5 um:
//   K. M. McPeak et al., ACS Photonics 2, 326-333 (2015) for 0.150 - 1.700 um;
//   M. A. Ordal et al., Appl. Opt. 27, 1203-1209 (1988) for 2.0 - 12.5 um.
// CHLOROPHYLL a condensed phase, 0.230 - 0.700 um:
//   Imaginary part k(lambda) derived from the measured molar extinction spectrum
//   of chlorophyll a in diethyl ether, PhotochemCAD 2.1a (H. Du et al.,
//   Photochem. Photobiol. 68, 141-142, 1998; J. M. Dixon et al., Photochem.
//   Photobiol. 81, 212-213, 2005; data mirror omlc.org/spectra/PhotochemCAD,
//   scan by J. Li 1997, scaled to epsilon(427.8 nm)=111700 M^-1 cm^-1 after
//   H. H. Strain et al., Biochim. Biophys. Acta 75, 306-311, 1963).  The
//   extinction is converted to a pure condensed phase with M = 893.51 g/mol and
//   an assumed density of 1.1 g/cm^3: alpha = 100 ln(10) epsilon c with
//   c = 1.2311 mol/L, k = alpha lambda / (4 pi).  Real part n(lambda) obtained
//   by the exact iterative Kramers-Kronig transform of epsilon=(n+ik)^2 on a
//   1 nm grid, with a constant background permittivity chosen so n(700 nm)=1.50
//   (anchoring assumption in the transparent red tail).  Large n excursions near
//   the Soret (428 nm) and Qy (662 nm) bands are the physically required
//   anomalous dispersion of a strongly absorbing dye (k ~ 1).
static const double water_LAM[] = {1.99986e-7, 2.19786e-7, 2.50035e-7, 2.79898e-7, 2.99916e-7, 3.19890e-7, 3.49945e-7, 3.80189e-7, 3.99945e-7, 4.29536e-7, 4.49780e-7, 4.79733e-7, 5.00035e-7, 5.29663e-7, 5.49541e-7, 5.90201e-7, 6.19441e-7, 6.50130e-7, 6.80769e-7, 6.99842e-7, 7.49894e-7, 7.99834e-7, 8.49180e-7, 8.99498e-7, 9.70510e-7, 0.00000100000, 0.00000109901, 0.00000119950, 0.00000130017, 0.00000144877, 0.00000154882, 0.00000164816, 0.00000179887, 0.00000194089, 0.00000199986, 0.00000219786, 0.00000250035, 0.00000299916, 0.00000349945, 0.00000399945, 0.00000500035, 0.00000599791, 0.00000799834, 0.0000100000, 0.0000119950};
static const double water_N[] = {1.45172, 1.42160, 1.39499, 1.37907, 1.37144, 1.36538, 1.35822, 1.35274, 1.34979, 1.34607, 1.34389, 1.34109, 1.33943, 1.33727, 1.33597, 1.33361, 1.33211, 1.33068, 1.32945, 1.32877, 1.32720, 1.32587, 1.32472, 1.32365, 1.32225, 1.32170, 1.31987, 1.31801, 1.31605, 1.31306, 1.31092, 1.30834, 1.30342, 1.29859, 1.29691, 1.28579, 1.25347, 1.35292, 1.38421, 1.33393, 1.30588, 1.24286, 1.26816, 1.19316, 1.08748};
static const double water_K[] = {1.10101e-7, 1.26996e-8, 9.30658e-9, 5.79149e-9, 4.14754e-9, 3.19000e-9, 2.52808e-9, 1.93995e-9, 1.58048e-9, 1.08840e-9, 8.08705e-10, 7.09235e-10, 9.24251e-10, 1.75707e-9, 2.44225e-9, 6.36488e-9, 1.39891e-8, 1.67413e-8, 2.30033e-8, 3.34804e-8, 1.55880e-7, 1.24965e-7, 2.92948e-7, 4.86172e-7, 0.00000350179, 0.00000299979, 0.00000170840, 0.0000119950, 0.0000140020, 0.000363739, 0.000134831, 0.0000759085, 0.000135922, 0.00190893, 0.00110101, 0.000337902, 0.00190016, 0.272139, 0.00939269, 0.00460034, 0.0124105, 0.106854, 0.0342602, 0.0507914, 0.198971};
static const NKTable water_TABLE = { Material::Water, "water", "see comments", 45, water_LAM, water_N, water_K };
static const double ice_LAM[] = {2.01000e-7, 2.10000e-7, 2.50000e-7, 3.00000e-7, 3.50000e-7, 3.90000e-7, 4.00000e-7, 4.30000e-7, 4.50000e-7, 4.80000e-7, 5.00000e-7, 5.50000e-7, 5.90000e-7, 6.20000e-7, 6.50000e-7, 7.00000e-7, 7.50000e-7, 8.00000e-7, 9.00000e-7, 0.00000100000, 0.00000120000, 0.00000140000, 0.00000150400, 0.00000180000, 0.00000200000, 0.00000250000, 0.00000300300, 0.00000350900, 0.00000396900, 0.00000500000, 0.00000606100, 0.00000793700, 0.0000100000, 0.0000119000};
static const double ice_N[] = {1.39140, 1.38010, 1.35090, 1.33390, 1.32490, 1.32030, 1.31940, 1.31700, 1.31570, 1.31400, 1.31300, 1.31100, 1.30970, 1.30880, 1.30800, 1.30690, 1.30590, 1.30490, 1.30320, 1.30150, 1.29800, 1.29390, 1.29160, 1.28280, 1.27440, 1.22700, 1.03900, 1.45020, 1.36230, 1.33250, 1.30150, 1.30860, 1.19260, 1.25460};
static const double ice_K[] = {3.24900e-11, 2.00000e-11, 2.00000e-11, 2.00000e-11, 2.00000e-11, 2.00000e-11, 2.36500e-11, 4.14000e-11, 9.23900e-11, 2.86100e-10, 5.88900e-10, 2.28900e-9, 4.93000e-9, 8.58000e-9, 1.43000e-8, 2.90000e-8, 5.87000e-8, 1.34000e-7, 4.20000e-7, 0.00000162000, 0.00000671000, 0.0000198000, 0.000537300, 0.000141100, 0.00164000, 0.000753000, 0.438000, 0.0158600, 0.0111200, 0.0124000, 0.0643900, 0.0381900, 0.0500800, 0.409000};
static const NKTable ice_TABLE = { Material::Ice, "ice", "see comments", 34, ice_LAM, ice_N, ice_K };
static const double quartz_LAM[] = {2.10000e-7, 2.20000e-7, 2.40000e-7, 2.60000e-7, 2.80000e-7, 3.00000e-7, 3.20000e-7, 3.50000e-7, 3.80000e-7, 4.00000e-7, 4.50000e-7, 5.00000e-7, 5.50000e-7, 5.89000e-7, 6.50000e-7, 7.00000e-7, 8.00000e-7, 9.00000e-7, 0.00000100000, 0.00000120000, 0.00000140000, 0.00000150000, 0.00000154036, 0.00000160051, 0.00000169952, 0.00000179986, 0.00000200000, 0.00000220070, 0.00000250000, 0.00000269978, 0.00000300120, 0.00000350140, 0.00000400000, 0.00000449640, 0.00000500000, 0.00000549451, 0.00000599520, 0.00000700280, 0.00000798722, 0.00000850340, 0.00000899281, 0.00000950570, 0.0000100000, 0.0000110132, 0.0000120192, 0.0000139665};
static const double quartz_N[] = {1.53836, 1.52845, 1.51333, 1.50239, 1.49416, 1.48779, 1.48274, 1.47689, 1.47248, 1.47012, 1.46557, 1.46233, 1.45991, 1.45841, 1.45653, 1.45529, 1.45332, 1.45175, 1.45042, 1.44805, 1.44578, 1.44462, 1.44323, 1.44262, 1.44157, 1.44043, 1.43793, 1.43511, 1.43030, 1.42665, 1.42042, 1.40794, 1.39231, 1.37274, 1.34748, 1.31532, 1.27174, 1.11384, 0.521320, 0.567820, 0.579310, 2.47376, 2.81180, 1.93656, 1.73247, 1.78013};
static const double quartz_K[] = {0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.0000200000, 0.0000200000, 0.0000200000, 0.0000300000, 0.0000400000, 0.0000500000, 0.0000800000, 0.000100000, 0.000140000, 0.000220000, 0.000350000, 0.000520000, 0.000760000, 0.00110000, 0.00160000, 0.00432000, 0.253400, 0.823060, 1.74424, 1.99475, 0.532170, 0.0469600, 0.184980, 0.0958600};
static const NKTable quartz_TABLE = { Material::Quartz, "quartz", "see comments", 46, quartz_LAM, quartz_N, quartz_K };
static const double air_LAM[] = {2.00000e-7, 2.20000e-7, 2.50000e-7, 2.80000e-7, 3.00000e-7, 3.20000e-7, 3.50000e-7, 3.80000e-7, 4.00000e-7, 4.50000e-7, 4.80000e-7, 5.00000e-7, 5.50000e-7, 5.89000e-7, 6.20000e-7, 6.50000e-7, 7.00000e-7, 7.50000e-7, 8.00000e-7, 8.50000e-7, 9.00000e-7, 0.00000100000, 0.00000120000, 0.00000140000, 0.00000160000, 0.00000180000, 0.00000200000, 0.00000250000, 0.00000300000, 0.00000350000, 0.00000400000, 0.00000500000, 0.00000600000, 0.00000800000, 0.0000100000, 0.0000120000, 0.0000140000};
static const double air_N[] = {1.000324076, 1.000312245, 1.000301462, 1.000294754, 1.000291554, 1.000289024, 1.000286106, 1.000283918, 1.000282748, 1.000280519, 1.000279522, 1.000278960, 1.000277824, 1.000277139, 1.000276687, 1.000276311, 1.000275792, 1.000275376, 1.000275037, 1.000274756, 1.000274522, 1.000274156, 1.000273682, 1.000273397, 1.000273212, 1.000273086, 1.000272996, 1.000272858, 1.000272783, 1.000272738, 1.000272709, 1.000272674, 1.000272655, 1.000272637, 1.000272628, 1.000272623, 1.000272621};
static const double air_K[] = {0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000, 0.00000};
static const NKTable air_TABLE = { Material::Air, "air", "see comments", 37, air_LAM, air_N, air_K };
static const double gold_LAM[] = {1.99300e-7, 2.11900e-7, 2.21400e-7, 2.31300e-7, 2.42600e-7, 2.49000e-7, 2.61600e-7, 2.76100e-7, 3.00900e-7, 3.20400e-7, 3.54200e-7, 3.81500e-7, 3.97400e-7, 4.13300e-7, 4.50900e-7, 4.71400e-7, 4.95900e-7, 5.20900e-7, 5.48600e-7, 5.82100e-7, 6.16800e-7, 6.59500e-7, 7.04500e-7, 7.56000e-7, 8.21100e-7, 8.92000e-7, 9.84000e-7, 0.00000108800, 0.00000121600, 0.00000139300, 0.00000161000, 0.00000193700, 0.00000200000, 0.00000250000, 0.00000308000, 0.00000364000, 0.00000400000, 0.00000500000, 0.00000571000, 0.00000800000, 0.0000100000, 0.0000125000};
static const double gold_N[] = {1.33000, 1.30000, 1.30000, 1.30000, 1.32000, 1.33000, 1.35000, 1.43000, 1.53000, 1.54000, 1.50000, 1.46000, 1.47000, 1.46000, 1.38000, 1.31000, 1.04000, 0.620000, 0.430000, 0.290000, 0.210000, 0.140000, 0.130000, 0.140000, 0.160000, 0.170000, 0.220000, 0.270000, 0.350000, 0.430000, 0.560000, 0.920000, 0.581000, 0.890000, 1.31000, 1.81000, 2.20000, 3.50000, 4.54000, 8.29000, 12.1000, 18.2000};
static const double gold_K[] = {1.25100, 1.35000, 1.42700, 1.49700, 1.57700, 1.63100, 1.74900, 1.84700, 1.88900, 1.89800, 1.86600, 1.93300, 1.95200, 1.95800, 1.91400, 1.84900, 1.83300, 2.08100, 2.45500, 2.86300, 3.27200, 3.69700, 4.10300, 4.54200, 5.08300, 5.66300, 6.35000, 7.15000, 8.14500, 9.51900, 11.2100, 13.7800, 14.3000, 18.0000, 22.2000, 26.3000, 28.9000, 36.0000, 41.0000, 56.2000, 69.2000, 84.7000};
static const NKTable gold_TABLE = { Material::Gold, "gold", "see comments", 42, gold_LAM, gold_N, gold_K };
static const double aluminum_LAM[] = {1.50000e-7, 1.80000e-7, 2.00000e-7, 2.20000e-7, 2.40000e-7, 2.60000e-7, 2.80000e-7, 3.00000e-7, 3.20000e-7, 3.50000e-7, 3.80000e-7, 4.00000e-7, 4.20000e-7, 4.50000e-7, 4.80000e-7, 5.00000e-7, 5.20000e-7, 5.50000e-7, 5.80000e-7, 6.00000e-7, 6.20000e-7, 6.50000e-7, 6.80000e-7, 7.00000e-7, 7.50000e-7, 8.00000e-7, 8.50000e-7, 9.00000e-7, 9.50000e-7, 0.00000100000, 0.00000110000, 0.00000120000, 0.00000130000, 0.00000143000, 0.00000150000, 0.00000160000, 0.00000170000, 0.00000200000, 0.00000250000, 0.00000308000, 0.00000364000, 0.00000400000, 0.00000500000, 0.00000571000, 0.00000800000, 0.0000100000, 0.0000125000};
static const double aluminum_N[] = {0.0953908, 0.0997157, 0.110803, 0.116173, 0.133003, 0.150723, 0.178635, 0.204992, 0.237666, 0.283498, 0.335956, 0.375151, 0.417648, 0.489220, 0.568005, 0.625686, 0.688336, 0.789405, 0.908570, 0.992466, 1.08816, 1.24636, 1.42602, 1.55975, 1.95836, 2.37365, 2.20490, 1.64716, 1.30216, 1.12664, 1.00991, 1.02174, 1.08668, 1.20898, 1.28570, 1.40098, 1.58402, 2.19627, 3.18156, 4.51043, 5.78880, 6.55799, 8.88665, 10.6258, 17.7086, 25.8326, 35.4923};
static const double aluminum_K[] = {1.28367, 1.65766, 1.90861, 2.15200, 2.39551, 2.63321, 2.86897, 3.10086, 3.32378, 3.66352, 4.00261, 4.22643, 4.44741, 4.77832, 5.10594, 5.32048, 5.53596, 5.85194, 6.16518, 6.36899, 6.56659, 6.85233, 7.11629, 7.27391, 7.57140, 7.52258, 7.18809, 7.39305, 7.92872, 8.51160, 9.64992, 10.7058, 11.7197, 12.9920, 13.6603, 14.6087, 15.5563, 20.9694, 26.0738, 31.6532, 36.8790, 40.1847, 49.1317, 55.5445, 75.3206, 90.7204, 107.264};
static const NKTable aluminum_TABLE = { Material::Aluminum, "aluminum", "see comments", 47, aluminum_LAM, aluminum_N, aluminum_K };
static const double iron_LAM[] = {1.99000e-7, 2.12000e-7, 2.21000e-7, 2.31000e-7, 2.43000e-7, 2.49000e-7, 2.62000e-7, 2.84000e-7, 3.01000e-7, 3.20000e-7, 3.54000e-7, 3.81000e-7, 3.97000e-7, 4.13000e-7, 4.51000e-7, 4.71000e-7, 4.96000e-7, 5.21000e-7, 5.49000e-7, 5.82000e-7, 6.17000e-7, 6.59000e-7, 7.04000e-7, 7.56000e-7, 8.21000e-7, 8.92000e-7, 9.84000e-7, 0.00000108800, 0.00000121600, 0.00000139300, 0.00000161000, 0.00000193700, 0.00000200000, 0.00000250000, 0.00000308000, 0.00000364000, 0.00000400000, 0.00000500000, 0.00000571000, 0.00000800000, 0.0000100000, 0.0000125000};
static const double iron_N[] = {1.45000, 1.47000, 1.47000, 1.48000, 1.50000, 1.51000, 1.56000, 1.64000, 1.67000, 1.74000, 1.93000, 2.12000, 2.24000, 2.35000, 2.59000, 2.67000, 2.74000, 2.86000, 2.95000, 2.94000, 2.88000, 2.92000, 2.86000, 2.87000, 2.94000, 2.96000, 2.92000, 2.97000, 3.03000, 3.09000, 3.11000, 3.17000, 3.84758, 4.05433, 4.27405, 4.48073, 4.61400, 4.98222, 5.25072, 6.16620, 7.06866, 8.34676};
static const double iron_K[] = {1.40000, 1.43000, 1.47000, 1.53000, 1.61000, 1.66000, 1.75000, 1.88000, 2.00000, 2.12000, 2.35000, 2.50000, 2.58000, 2.65000, 2.77000, 2.82000, 2.88000, 2.91000, 2.93000, 2.99000, 3.05000, 3.10000, 3.19000, 3.28000, 3.39000, 3.56000, 3.79000, 4.06000, 4.39000, 4.83000, 5.39000, 6.12000, 6.71517, 8.03605, 9.57972, 11.0812, 12.0567, 14.7318, 16.6344, 22.6722, 27.9017, 34.3840};
static const NKTable iron_TABLE = { Material::Iron, "iron", "see comments", 42, iron_LAM, iron_N, iron_K };
static const double chlorophyll_LAM[] = {2.30000e-7, 2.40000e-7, 2.50000e-7, 2.60000e-7, 2.80000e-7, 3.00000e-7, 3.20000e-7, 3.40000e-7, 3.60000e-7, 3.80000e-7, 3.90000e-7, 4.00000e-7, 4.10000e-7, 4.20000e-7, 4.28000e-7, 4.35000e-7, 4.45000e-7, 4.55000e-7, 4.70000e-7, 4.90000e-7, 5.10000e-7, 5.30000e-7, 5.50000e-7, 5.70000e-7, 5.90000e-7, 6.10000e-7, 6.20000e-7, 6.30000e-7, 6.45000e-7, 6.55000e-7, 6.62000e-7, 6.70000e-7, 6.80000e-7, 6.90000e-7, 7.00000e-7};
static const double chlorophyll_N[] = {0.92025, 0.95441, 0.97903, 0.99284, 0.95677, 0.94221, 0.92969, 0.91330, 0.85166, 0.91109, 0.89174, 0.87358, 1.0348, 1.0517, 1.4884, 2.0526, 1.7336, 1.5182, 1.3795, 1.2901, 1.2350, 1.2010, 1.1640, 1.1289, 1.1042, 1.0791, 1.1104, 1.0552, 0.75558, 0.74186, 1.6140, 2.0677, 1.7260, 1.5521, 1.5006};
static const double chlorophyll_K[] = {0.12507, 0.12844, 0.12442, 0.10608, 0.10172, 0.12425, 0.16176, 0.15906, 0.26655, 0.37064, 0.38406, 0.56940, 0.65729, 0.78792, 1.0733, 0.62373, 0.070549, 0.018021, 0.010580, 0.018846, 0.023076, 0.045504, 0.034367, 0.086318, 0.067303, 0.17617, 0.17133, 0.12166, 0.29707, 0.98693, 1.2196, 0.47519, 0.052387, 0.013752, 0.0070900};
static const NKTable chlorophyll_TABLE = { Material::Chlorophyll, "chlorophyll", "see comments", 35, chlorophyll_LAM, chlorophyll_N, chlorophyll_K };
static const NKTable* const kTables[] = {
    &water_TABLE, &ice_TABLE, &quartz_TABLE, &air_TABLE,
    &iron_TABLE, &gold_TABLE, &aluminum_TABLE, &chlorophyll_TABLE
};

const NKTable& nkTable(Material m) {
    int idx = static_cast<int>(m);
    if (idx < 0 || idx >= static_cast<int>(Material::Count)) idx = 0;
    return *kTables[idx];
}
const char* materialName(Material m) { return nkTable(m).name; }
void nkRange(Material m, double& minLambdaM, double& maxLambdaM) {
    const NKTable& t = nkTable(m);
    minLambdaM = t.lambdaM[0];
    maxLambdaM = t.lambdaM[t.count - 1];
}
OpticalConstants refractiveIndexChecked(Material m, double lambdaM, bool& insideRange) {
    const NKTable& t = nkTable(m);
    OpticalConstants out;
    if (!(lambdaM > 0.0)) { insideRange = false; out.n = t.n[0]; out.k = t.k[0]; return out; }
    double lo = t.lambdaM[0], hi = t.lambdaM[t.count - 1];
    insideRange = (lambdaM >= lo && lambdaM <= hi);
    double L = std::clamp(lambdaM, lo, hi);
    int i = 0;
    while (i + 1 < t.count && t.lambdaM[i + 1] < L) ++i;
    if (i >= t.count - 1) i = t.count - 2;
    double l0 = t.lambdaM[i], l1 = t.lambdaM[i + 1];
    double x0 = std::log(l0), x1 = std::log(l1);
    double x = std::log(L);
    double tt = (x1 > x0) ? (x - x0) / (x1 - x0) : 0.0;
    tt = std::clamp(tt, 0.0, 1.0);
    double n0 = t.n[i], n1 = t.n[i + 1];
    double k0 = t.k[i], k1 = t.k[i + 1];
    out.n = n0 + tt * (n1 - n0);
    if (k0 > 0.0 && k1 > 0.0) {
        out.k = std::exp(std::log(k0) + tt * (std::log(k1) - std::log(k0))); // log-k interpolation
    } else {
        out.k = k0 + tt * (k1 - k0);
    }
    out.k = std::max(0.0, out.k);
    return out;
}
OpticalConstants refractiveIndex(Material m, double lambdaM) {
    bool inside = false;
    return refractiveIndexChecked(m, lambdaM, inside);
}
cplx complexRefractiveIndex(Material m, double lambdaM) {
    OpticalConstants oc = refractiveIndex(m, lambdaM);
    return cplx(oc.n, oc.k);
}

double kramersKronigN(const std::vector<double>& lambdaM, const std::vector<double>& k,
                      double lambdaTargetM, double nBackground) {
    const size_t N = std::min(lambdaM.size(), k.size());
    if (N < 2) return nBackground;
    double a = lambdaM[0], b = lambdaM[N - 1];
    if (!(lambdaTargetM > a && lambdaTargetM < b)) {
        // Endpoint / outside: principal value integral of truncated band diverges at
        // a band edge; return background (the band's contribution is accounted for
        // only against a complete spectrum).
        return nBackground;
    }
    // Locate bracketing interval and interpolate k + derivative at target.
    size_t i0 = 0;
    while (i0 + 1 < N - 1 && lambdaM[i0 + 1] < lambdaTargetM) ++i0;
    double l0 = lambdaM[i0], l1 = lambdaM[i0 + 1];
    double t = (l1 > l0) ? (lambdaTargetM - l0) / (l1 - l0) : 0.0;
    t = std::clamp(t, 0.0, 1.0);
    double kt = k[i0] * (1.0 - t) + k[i0 + 1] * t;
    double slope = (l1 > l0) ? (k[i0 + 1] - k[i0]) / (l1 - l0) : 0.0;
    double lt = lambdaTargetM;
    double lt2 = lt * lt;
    auto H = [&](double lp, double kp) -> double {
        if (std::fabs(lp - lt) < 1e-15 * lt) {
            return (1.0 / kPi) * (1.5 * kt / lt - slope);
        }
        return (2.0 / kPi) * kp * lt2 / (lp * (lt2 - lp * lp)) - (1.0 / kPi) * kt / (lt - lp);
    };
    double sum = 0.0;
    for (size_t i = 0; i + 1 < N; ++i) {
        double x0 = lambdaM[i], x1 = lambdaM[i + 1];
        double h0 = H(x0, k[i]), h1 = H(x1, k[i + 1]);
        sum += 0.5 * (h0 + h1) * (x1 - x0);
    }
    double sing = (kt / kPi) * std::log(std::fabs((lt - a) / (b - lt)));
    return nBackground + sum + sing;
}
std::vector<double> kramersKronigNTable(const std::vector<double>& lambdaM,
                                        const std::vector<double>& k,
                                        const std::vector<double>& targetsM,
                                        double nBackground) {
    std::vector<double> out(targetsM.size(), nBackground);
    for (size_t i = 0; i < targetsM.size(); ++i)
        out[i] = kramersKronigN(lambdaM, k, targetsM[i], nBackground);
    return out;
}

// ============================================================================
// 2. Fresnel (complex angle) and thin-film characteristic matrix
// ============================================================================
namespace {
// cos(theta_t) inside medium nj for given n0*sin(theta0); branch chosen so the
// normal wavevector nj*cos(theta_t) has Im >= 0 (decaying) or Re > 0 if real.
cplx cosThetaInMedium(cplx n0, cplx nj, double sinTheta0) {
    cplx sn = n0 * sinTheta0 / nj;
    cplx ct = std::sqrt(cplx(1.0, 0.0) - sn * sn);
    cplx kz = nj * ct;
    if (kz.imag() < 0.0 || (kz.imag() == 0.0 && kz.real() < 0.0)) ct = -ct;
    return ct;
}
} // namespace

FresnelResult fresnelComplex(cplx n1, cplx n2, double thetaIRad) {
    FresnelResult r;
    double ci = std::cos(thetaIRad);
    double si = std::sin(thetaIRad);
    cplx ct = cosThetaInMedium(n1, n2, si);
    cplx n1ci = n1 * ci;
    cplx n2ct = n2 * ct;
    r.rs = (n1ci - n2ct) / (n1ci + n2ct);
    r.rp = (n2 * ci - n1 * ct) / (n2 * ci + n1 * ct);
    r.Rs = std::norm(r.rs);
    r.Rp = std::norm(r.rp);
    r.Runpolarized = 0.5 * (r.Rs + r.Rp);
    r.phaseS = std::arg(r.rs);
    r.phaseP = std::arg(r.rp);
    double sinT2 = (std::abs(n1) / std::max(std::abs(n2), 1e-30)) * std::fabs(si);
    bool lossless = (std::fabs(n1.imag()) < 1e-14 && std::fabs(n2.imag()) < 1e-14);
    r.tir = lossless && (std::abs(n1.real()) > std::abs(n2.real())) && (sinT2 > 1.0);
    if (std::fabs(ct.imag()) < 1e-13) {
        r.thetaT = std::atan2(std::fabs((n1 * si / n2).real()), std::fabs(ct.real()));
    } else {
        r.thetaT = kNaN;
    }
    return r;
}

ThinFilmResult thinFilmReflection(cplx nIncident, const std::vector<ThinFilmLayer>& layers,
                                  cplx nSubstrate, double thetaIRad, double lambdaM) {
    ThinFilmResult out;
    if (!(lambdaM > 0.0)) {
        out.rs = cplx(1.0, 0.0);
        out.rp = cplx(-1.0, 0.0);
        out.Rs = out.Rp = out.Runpolarized = 1.0;
        return out;
    }
    double sin0 = std::sin(thetaIRad);
    double ci = std::cos(thetaIRad);
    // s-polarisation admittance eta = n cos(theta); p-polarisation eta = n / cos(theta).
    // With the exp(-i omega t) convention used by the measured tables (n = n + i k,
    // k >= 0), a forward wave inside a layer accumulates phase exp(+i delta), delta =
    // 2 pi n cos(theta) d / lambda, so the back-to-front field transfer matrix is
    //   [[ cos d, -i sin d / eta ], [ -i eta sin d, cos d ]].
    // The stack is built from the substrate outward, i.e. layers are consumed in
    // reverse order because layers[0] is adjacent to the incident medium.
    auto solve = [&](bool isP) -> cplx {
        cplx eta0 = isP ? (nIncident / ci) : (nIncident * ci);
        cplx ctSub = cosThetaInMedium(nIncident, nSubstrate, sin0);
        cplx etaSub = isP ? (nSubstrate / ctSub) : (nSubstrate * ctSub);
        cplx B(1.0, 0.0), C = etaSub;
        cplx negI(0.0, -1.0);
        for (int li = static_cast<int>(layers.size()) - 1; li >= 0; --li) {
            const ThinFilmLayer& layer = layers[static_cast<size_t>(li)];
            cplx ct = cosThetaInMedium(nIncident, layer.n, sin0);
            cplx eta = isP ? (layer.n / ct) : (layer.n * ct);
            cplx delta = (2.0 * kPi * layer.n * ct * layer.thicknessM) / lambdaM;
            cplx cd = std::cos(delta);
            cplx sd = std::sin(delta);
            cplx Bn = cd * B + (negI * sd / eta) * C;
            cplx Cn = (negI * eta * sd) * B + cd * C;
            B = Bn;
            C = Cn;
        }
        return (eta0 * B - C) / (eta0 * B + C);
    };
    out.rs = solve(false);
    // The p admittance form above yields the tangential-field / Hecht TM convention
    // (-r_p of fresnelComplex at normal incidence).  Negating converts the whole
    // stack amplitude to the Fresnel convention used by fresnelComplex:
    //   r_p = (n2 cos(theta1) - n1 cos(theta2)) / (n2 cos(theta1) + n1 cos(theta2)).
    out.rp = -solve(true);
    out.Rs = std::norm(out.rs);
    out.Rp = std::norm(out.rp);
    out.Runpolarized = 0.5 * (out.Rs + out.Rp);
    return out;
}

// ============================================================================
// 3. Mie scattering (Bohren-Huffman), Mueller matrices, Rayleigh, PSD, phase
// ============================================================================
namespace {
struct MieSeries {
    int nmax = 0;
    double qext = 0.0, qsca = 0.0, g = 0.0;
    std::vector<cplx> a, b;
};

// Full Mie coefficient set for size parameter x and relative index m = n_p/n_med.
// Uses the logarithmic-derivative downward recurrence for D_n(m x) (BH 4.89) and
// upward recurrences for the Riccati-Bessel functions psi_n(x), chi_n(x).
MieSeries computeMieSeries(double x, cplx m) {
    MieSeries out;
    if (!(x > 0.0)) return out;
    int nmax = static_cast<int>(std::floor(x + 4.0 * std::cbrt(x) + 2.0)) + 6;
    if (nmax < 6) nmax = 6;
    if (nmax > 60000) nmax = 60000;
    out.nmax = nmax;
    out.a.assign(static_cast<size_t>(nmax) + 1, cplx(0.0, 0.0));
    out.b.assign(static_cast<size_t>(nmax) + 1, cplx(0.0, 0.0));
    cplx z = m * x;
    std::vector<cplx> D(static_cast<size_t>(nmax) + 2, cplx(0.0, 0.0));
    D[static_cast<size_t>(nmax) + 1] = cplx(0.0, 0.0);
    for (int n = nmax + 1; n >= 1; --n) {
        cplx nz = cplx(static_cast<double>(n), 0.0) / z;
        D[static_cast<size_t>(n - 1)] = nz - cplx(1.0, 0.0) / (D[static_cast<size_t>(n)] + nz);
    }
    std::vector<double> psi(static_cast<size_t>(nmax) + 2, 0.0);
    std::vector<double> chi(static_cast<size_t>(nmax) + 2, 0.0);
    psi[0] = std::sin(x);
    chi[0] = std::cos(x);
    if (nmax >= 1) {
        psi[1] = std::sin(x) / x - std::cos(x);
        chi[1] = std::cos(x) / x + std::sin(x);
    }
    for (int n = 2; n <= nmax + 1; ++n) {
        double f = (2.0 * n - 1.0) / x;
        psi[static_cast<size_t>(n)] = f * psi[static_cast<size_t>(n - 1)] - psi[static_cast<size_t>(n - 2)];
        chi[static_cast<size_t>(n)] = f * chi[static_cast<size_t>(n - 1)] - chi[static_cast<size_t>(n - 2)];
    }
    double sumExt = 0.0, sumSca = 0.0;
    for (int n = 1; n <= nmax; ++n) {
        cplx xi_n(psi[static_cast<size_t>(n)], -chi[static_cast<size_t>(n)]);
        cplx xi_nm1(psi[static_cast<size_t>(n - 1)], -chi[static_cast<size_t>(n - 1)]);
        cplx nnx(static_cast<double>(n) / x, 0.0);
        cplx termA = D[static_cast<size_t>(n)] / m + nnx;
        cplx termB = m * D[static_cast<size_t>(n)] + nnx;
        cplx an = (termA * psi[static_cast<size_t>(n)] - psi[static_cast<size_t>(n - 1)]) /
                  (termA * xi_n - xi_nm1);
        cplx bn = (termB * psi[static_cast<size_t>(n)] - psi[static_cast<size_t>(n - 1)]) /
                  (termB * xi_n - xi_nm1);
        out.a[static_cast<size_t>(n)] = an;
        out.b[static_cast<size_t>(n)] = bn;
        double w = 2.0 * n + 1.0;
        sumExt += w * (an.real() + bn.real());
        sumSca += w * (std::norm(an) + std::norm(bn));
    }
    out.qext = 2.0 / (x * x) * sumExt;
    out.qsca = 2.0 / (x * x) * sumSca;
    // asymmetry factor (BH 4.80)
    double gnum = 0.0;
    for (int n = 1; n <= nmax; ++n) {
        const cplx& an = out.a[static_cast<size_t>(n)];
        const cplx& bn = out.b[static_cast<size_t>(n)];
        double w = 2.0 * n + 1.0;
        gnum += (w / (static_cast<double>(n) * (n + 1.0))) * (an * std::conj(bn)).real();
        if (n < nmax) {
            const cplx& an1 = out.a[static_cast<size_t>(n + 1)];
            const cplx& bn1 = out.b[static_cast<size_t>(n + 1)];
            double nn = static_cast<double>(n) * (n + 2.0) / (n + 1.0);
            gnum += nn * ((an * std::conj(an1)).real() + (bn * std::conj(bn1)).real());
        }
    }
    out.g = (sumSca > 1e-300) ? (4.0 / (x * x * out.qsca)) * gnum : 0.0;
    out.g = std::clamp(out.g, -1.0, 1.0);
    return out;
}

struct MieEff { double qext = 0.0, qsca = 0.0, g = 0.0; };
MieEff mieEfficienciesCore(double radiusM, double lambdaM, cplx m, double mediumIndex) {
    MieEff e;
    double x = 2.0 * kPi * radiusM * mediumIndex / lambdaM;
    if (!(x > 0.0)) return e;
    MieSeries s = computeMieSeries(x, m);
    e.qext = s.qext; e.qsca = s.qsca; e.g = s.g;
    return e;
}
} // namespace

Mat4 mieMueller(cplx S1, cplx S2) {
    Mat4 M;
    double s1n = std::norm(S1), s2n = std::norm(S2);
    M.m[0][0] = 0.5 * (s2n + s1n);
    M.m[0][1] = 0.5 * (s2n - s1n);
    M.m[1][0] = M.m[0][1];
    M.m[1][1] = M.m[0][0];
    cplx cross = S2 * std::conj(S1);
    M.m[2][2] = cross.real();
    M.m[2][3] = cross.imag();
    M.m[3][2] = -cross.imag();
    M.m[3][3] = cross.real();
    return M;
}

Mat4 normalizeMuellerToPhase(const Mat4& mueller, double k, double sigmaScaM2) {
    Mat4 out;
    double norm = k * k * sigmaScaM2;
    if (!(norm > 1e-300)) return out;
    double s = 1.0 / norm;
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) out.m[i][j] = mueller.m[i][j] * s;
    return out;
}


MieAngularResult mieAngular(double radiusM, double lambdaM, cplx relativeIndex,
                            int nTheta, double mediumIndex) {
    MieAngularResult res;
    res.radiusM = radiusM; res.lambdaM = lambdaM; res.mediumIndex = mediumIndex;
    res.relativeIndex = relativeIndex;
    res.nTheta = std::max(2, nTheta);
    if (!(radiusM > 0.0) || !(lambdaM > 0.0) || !(mediumIndex > 0.0)) return res;
    res.x = 2.0 * kPi * radiusM * mediumIndex / lambdaM;
    MieSeries s = computeMieSeries(res.x, relativeIndex);
    res.qext = s.qext; res.qsca = s.qsca;
    res.qabs = std::max(0.0, res.qext - res.qsca);
    res.g = s.g;
    double area = kPi * radiusM * radiusM;
    res.sigmaExtM2 = area * res.qext;
    res.sigmaScaM2 = area * res.qsca;
    res.sigmaAbsM2 = area * res.qabs;
    res.thetaRad.resize(static_cast<size_t>(res.nTheta));
    res.cosTheta.resize(static_cast<size_t>(res.nTheta));
    res.S1.assign(static_cast<size_t>(res.nTheta), cplx(0.0, 0.0));
    res.S2.assign(static_cast<size_t>(res.nTheta), cplx(0.0, 0.0));
    for (int j = 0; j < res.nTheta; ++j) {
        double theta = kPi * static_cast<double>(j) / (res.nTheta - 1);
        double mu = std::cos(theta);
        res.thetaRad[static_cast<size_t>(j)] = theta;
        res.cosTheta[static_cast<size_t>(j)] = mu;
    }
    // Each angle has its own recurrence. Work on a block together so
    // adjacent lanes share the series coefficients and divide only once
    // per order. Keep the summation order and double precision per lane.
    auto evaluate = [&]<int count>(int base) {
        double mu[count], prev[count]{}, current[count];
        double r1[count]{}, i1[count]{}, r2[count]{}, i2[count]{};
        for (int j=0;j<count;++j) {
            mu[j] = res.cosTheta[base+j];
            current[j] = 1.; // pi_1, with prev = pi_0
        }
        for (int n = 1; n <= s.nmax; ++n) {
            const double w = (2.0 * n + 1.0) / (static_cast<double>(n) * (n + 1.0));
            const double a = (2.0*n+1.0)/n, b = (n+1.0)/n;
            const cplx& an = s.a[static_cast<size_t>(n)];
            const cplx& bn = s.b[static_cast<size_t>(n)];
            for (int j=0;j<count;++j) {
                const double p = current[j];
                const double t = n*mu[j]*p - (n+1.0)*prev[j];
                r1[j] += w * (an.real()*p + bn.real()*t);
                i1[j] += w * (an.imag()*p + bn.imag()*t);
                r2[j] += w * (an.real()*t + bn.real()*p);
                i2[j] += w * (an.imag()*t + bn.imag()*p);
                current[j] = a*mu[j]*p - b*prev[j];
                prev[j] = p;
            }
        }
        for (int j=0;j<count;++j) {
            res.S1[base+j] = {r1[j],i1[j]};
            res.S2[base+j] = {r2[j],i2[j]};
        }
    };
    int j=0;
    for (;res.nTheta-j>=16;j+=16) evaluate.template operator()<16>(j);
    for (;j<res.nTheta;++j) evaluate.template operator()<1>(j);
    return res;
}

double rayleighPhase(double cosTheta) {
    double mu2 = cosTheta * cosTheta;
    return (3.0 / (16.0 * kPi)) * (1.0 + mu2);
}

Mat4 rayleighPhaseMatrix(double cosTheta) {
    Mat4 M;
    double mu = cosTheta;
    double f = 3.0 / (16.0 * kPi);
    double mu2 = mu * mu;
    M.m[0][0] = f * (1.0 + mu2);
    M.m[0][1] = f * (mu2 - 1.0);
    M.m[1][0] = M.m[0][1];
    M.m[1][1] = M.m[0][0];
    M.m[2][2] = f * 2.0 * mu;
    M.m[3][3] = f * 2.0 * mu;
    return M;
}

double rayleighCrossSectionM2(double wavelengthM, double polarizabilityVolumeM3,
                              double mediumIndex) {
    if (!(wavelengthM > 0.0)) return 0.0;
    double k = 2.0 * kPi * mediumIndex / wavelengthM;
    double a = std::max(0.0, polarizabilityVolumeM3);
    return (8.0 * kPi / 3.0) * std::pow(k, 4.0) * a * a;
}

// ---- particle size distributions ----
namespace {
double psdRawShape(const PSD& psd, double r) {
    if (r <= 0.0) return 0.0;
    switch (psd.kind) {
        case PSDKind::Lognormal: {
            double sig = std::max(psd.sigma, 1e-6);
            double t = std::log(r / std::max(psd.r0M, 1e-300)) / sig;
            return std::exp(-0.5 * t * t) / (r * sig * std::sqrt(2.0 * kPi));
        }
        case PSDKind::Gamma: {
            double a = std::max(psd.alpha, 0.0);
            return std::pow(r, a) * std::exp(-r / std::max(psd.r0M, 1e-300));
        }
        case PSDKind::Exponential:
            return std::exp(-r / std::max(psd.r0M, 1e-300));
        case PSDKind::Monodisperse:
        default:
            return 0.0;
    }
}
struct PSDQuadrature {
    std::vector<double> r, w; // r_j, weight r_j dlnr_j
    double normalization = 0.0;
};
PSDQuadrature psdQuadrature(const PSD& psd, int n) {
    PSDQuadrature q;
    int N = std::max(8, n);
    q.r.resize(static_cast<size_t>(N));
    q.w.resize(static_cast<size_t>(N));
    double rMin = std::max(psd.rMinM, 1e-12);
    double rMax = std::max(psd.rMaxM, rMin * (1.0 + 1e-9));
    double lnMin = std::log(rMin), lnMax = std::log(rMax);
    double dln = (lnMax - lnMin) / N;
    double Z = 0.0;
    for (int j = 0; j < N; ++j) {
        double lnr = lnMin + (j + 0.5) * dln;
        double r = std::exp(lnr);
        q.r[static_cast<size_t>(j)] = r;
        q.w[static_cast<size_t>(j)] = r * dln;
        Z += psdRawShape(psd, r) * q.w[static_cast<size_t>(j)];
    }
    q.normalization = Z;
    return q;
}
} // namespace

double psdNumberDensity(const PSD& psd, double radiusM) {
    if (psd.kind == PSDKind::Monodisperse) return 0.0;
    PSDQuadrature q = psdQuadrature(psd, 512);
    if (!(q.normalization > 0.0)) return 0.0;
    return psd.numberDensityM3 * psdRawShape(psd, radiusM) / q.normalization;
}

PSDStats psdStats(const PSD& psd) {
    PSDStats s;
    s.numberDensityM3 = psd.numberDensityM3;
    if (psd.kind == PSDKind::Monodisperse) {
        double r = psd.r0M;
        s.meanRadiusM = r;
        s.stdRadiusM = 0.0;
        s.effectiveRadiusM = r;
        s.meanAreaM2 = kPi * r * r;
        return s;
    }
    PSDQuadrature q = psdQuadrature(psd, 2048);
    double Z = q.normalization;
    if (!(Z > 0.0)) return s;
    double m1 = 0.0, m2 = 0.0, m3 = 0.0, a = 0.0;
    for (size_t j = 0; j < q.r.size(); ++j) {
        double w = psdRawShape(psd, q.r[j]) * q.w[j];
        double r = q.r[j];
        m1 += w * r;
        m2 += w * r * r;
        m3 += w * r * r * r;
        a += w * kPi * r * r;
    }
    double mean = m1 / Z;
    double second = m2 / Z;
    s.meanRadiusM = mean;
    s.stdRadiusM = std::sqrt(std::max(0.0, second - mean * mean));
    s.effectiveRadiusM = (m2 > 0.0) ? m3 / m2 : 0.0;
    s.meanAreaM2 = a / Z;
    return s;
}
double psdEffectiveRadius(const PSD& psd) { return psdStats(psd).effectiveRadiusM; }

PolydisperseOptics polydisperseMie(const PSD& psd, double lambdaM, cplx relativeIndex,
                                   double mediumIndex, int nRadii) {
    PolydisperseOptics out;
    out.numberDensityM3 = psd.numberDensityM3;
    if (!(lambdaM > 0.0) || !(mediumIndex > 0.0)) return out;
    PSDStats stats = psdStats(psd);
    out.meanRadiusM = stats.meanRadiusM;
    out.effectiveRadiusM = stats.effectiveRadiusM;
    if (psd.kind == PSDKind::Monodisperse) {
        MieEff e = mieEfficienciesCore(psd.r0M, lambdaM, relativeIndex, mediumIndex);
        double area = kPi * psd.r0M * psd.r0M;
        out.extM_inv = psd.numberDensityM3 * area * e.qext;
        out.scaM_inv = psd.numberDensityM3 * area * e.qsca;
        out.absM_inv = std::max(0.0, out.extM_inv - out.scaM_inv);
        out.g = e.g;
        out.qextBar = e.qext;
        out.qscaBar = e.qsca;
        out.singleScatterAlbedo = out.extM_inv > 0.0 ? out.scaM_inv / out.extM_inv : 0.0;
        return out;
    }
    PSDQuadrature q = psdQuadrature(psd, std::max(8, nRadii));
    if (!(q.normalization > 0.0)) return out;
    double extSum = 0.0, scaSum = 0.0, gSum = 0.0;
    for (size_t j = 0; j < q.r.size(); ++j) {
        double r = q.r[j];
        double w = psdRawShape(psd, r) * q.w[j];
        MieEff e = mieEfficienciesCore(r, lambdaM, relativeIndex, mediumIndex);
        double area = kPi * r * r;
        extSum += w * area * e.qext;
        scaSum += w * area * e.qsca;
        gSum += w * area * e.qsca * e.g;
    }
    double factor = psd.numberDensityM3 / q.normalization;
    out.extM_inv = factor * extSum;
    out.scaM_inv = factor * scaSum;
    out.absM_inv = std::max(0.0, out.extM_inv - out.scaM_inv);
    out.g = (scaSum > 1e-300) ? gSum / scaSum : 0.0;
    out.g = std::clamp(out.g, -1.0, 1.0);
    double totalArea = psd.numberDensityM3 * std::max(stats.meanAreaM2, 1e-300);
    out.qextBar = out.extM_inv / totalArea;
    out.qscaBar = out.scaM_inv / totalArea;
    out.singleScatterAlbedo = out.extM_inv > 0.0 ? out.scaM_inv / out.extM_inv : 0.0;
    return out;
}

// ---- scalar phase functions ----
namespace {
void finalizePhaseTable(PhaseFunction& ph) {
    size_t n = ph.mu.size();
    if (n < 2) return;
    double integral = 0.0;
    for (size_t i = 0; i + 1 < n; ++i) {
        integral += 0.5 * (ph.P[i] + ph.P[i + 1]) * (ph.mu[i + 1] - ph.mu[i]);
    }
    integral *= 2.0 * kPi;
    if (!(integral > 0.0)) return;
    for (double& p : ph.P) p /= integral;
    ph.cdf.assign(n, 0.0);
    for (size_t i = 0; i + 1 < n; ++i) {
        double d = 0.5 * (ph.P[i] + ph.P[i + 1]) * (ph.mu[i + 1] - ph.mu[i]) * 2.0 * kPi;
        ph.cdf[i + 1] = ph.cdf[i] + d;
    }
    double total = ph.cdf.back();
    if (total > 0.0) {
        for (double& c : ph.cdf) c /= total;
        for (double& p : ph.P) p /= total;
    }
}
} // namespace

double PhaseFunction::eval(double cosTheta) const {
    double c = std::clamp(cosTheta, -1.0, 1.0);
    switch (kind) {
        case PhaseKind::Isotropic:
            return 1.0 / (4.0 * kPi);
        case PhaseKind::HenyeyGreenstein: {
            double gg = std::clamp(g, -0.999999, 0.999999);
            double den = 1.0 + gg * gg - 2.0 * gg * c;
            return (1.0 - gg * gg) / (4.0 * kPi * den * std::sqrt(den));
        }
        case PhaseKind::Rayleigh:
            return rayleighPhase(c);
        case PhaseKind::MieTable:
        default: {
            if (mu.size() < 2) return 1.0 / (4.0 * kPi);
            if (c <= mu.front()) return P.front();
            if (c >= mu.back()) return P.back();
            size_t i = static_cast<size_t>(std::upper_bound(mu.begin(), mu.end(), c) - mu.begin());
            if (i == 0) return P.front();
            if (i >= mu.size()) return P.back();
            double t = (c - mu[i - 1]) / std::max(mu[i] - mu[i - 1], 1e-30);
            return P[i - 1] * (1.0 - t) + P[i] * t;
        }
    }
}
double PhaseFunction::pdfMu(double cosTheta) const { return 2.0 * kPi * eval(cosTheta); }
double PhaseFunction::sampleCosTheta(double u) const {
    double uu = std::clamp(u, 0.0, 1.0 - 1e-15);
    switch (kind) {
        case PhaseKind::Isotropic:
            return 2.0 * uu - 1.0;
        case PhaseKind::HenyeyGreenstein: {
            double gg = std::clamp(g, -0.999999, 0.999999);
            if (std::fabs(gg) < 1e-8) return 2.0 * uu - 1.0;
            double ratio = (1.0 - gg * gg) / (1.0 - gg + 2.0 * gg * uu);
            return std::clamp((1.0 + gg * gg - ratio * ratio) / (2.0 * gg), -1.0, 1.0);
        }
        case PhaseKind::Rayleigh:
        default: {
            if (cdf.size() < 2) return 2.0 * uu - 1.0;
            size_t i = static_cast<size_t>(std::upper_bound(cdf.begin(), cdf.end(), uu) - cdf.begin());
            if (i == 0) return mu.front();
            if (i >= cdf.size()) return mu.back();
            double denom = cdf[i] - cdf[i - 1];
            double t = denom > 0.0 ? (uu - cdf[i - 1]) / denom : 0.0;
            return mu[i - 1] + t * (mu[i] - mu[i - 1]);
        }
    }
}
double PhaseFunction::meanCosine() const {
    if (kind == PhaseKind::Isotropic || kind == PhaseKind::Rayleigh) return 0.0;
    if (kind == PhaseKind::HenyeyGreenstein) return g;
    if (mu.size() < 2) return 0.0;
    double num = 0.0, den = 0.0;
    for (size_t i = 0; i + 1 < mu.size(); ++i) {
        double dmu = mu[i + 1] - mu[i];
        num += 0.5 * (mu[i] * P[i] + mu[i + 1] * P[i + 1]) * dmu;
        den += 0.5 * (P[i] + P[i + 1]) * dmu;
    }
    return den > 0.0 ? num / den : 0.0;
}

PhaseFunction isotropicPhase() {
    PhaseFunction ph;
    ph.kind = PhaseKind::Isotropic;
    return ph;
}
PhaseFunction henyeyGreensteinPhase(double g) {
    PhaseFunction ph;
    ph.kind = PhaseKind::HenyeyGreenstein;
    ph.g = std::clamp(g, -0.999999, 0.999999);
    return ph;
}
PhaseFunction rayleighPhaseFunction() {
    PhaseFunction ph;
    ph.kind = PhaseKind::Rayleigh;
    int n = 257;
    ph.mu.resize(static_cast<size_t>(n));
    ph.P.resize(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
        double m = -1.0 + 2.0 * i / (n - 1);
        ph.mu[static_cast<size_t>(i)] = m;
        ph.P[static_cast<size_t>(i)] = rayleighPhase(m);
    }
    finalizePhaseTable(ph);
    return ph;
}
PhaseFunction miePhaseFunction(double radiusM, double lambdaM, cplx relativeIndex,
                               int nTheta, double mediumIndex) {
    PhaseFunction ph;
    ph.kind = PhaseKind::MieTable;
    MieAngularResult r = mieAngular(radiusM, lambdaM, relativeIndex, nTheta, mediumIndex);
    if (r.nTheta < 2 || !(r.sigmaScaM2 > 0.0)) return isotropicPhase();
    double k = 2.0 * kPi * mediumIndex / lambdaM;
    double norm = k * k * r.sigmaScaM2;
    int n = r.nTheta;
    ph.mu.resize(static_cast<size_t>(n));
    ph.P.resize(static_cast<size_t>(n));
    for (int j = 0; j < n; ++j) {
        int src = n - 1 - j;
        double s11 = 0.5 * (std::norm(r.S1[static_cast<size_t>(src)]) +
                            std::norm(r.S2[static_cast<size_t>(src)]));
        ph.mu[static_cast<size_t>(j)] = r.cosTheta[static_cast<size_t>(src)];
        ph.P[static_cast<size_t>(j)] = s11 / norm;
    }
    ph.g = r.g;
    finalizePhaseTable(ph);
    return ph;
}
PhaseFunction polydisperseMiePhaseFunction(const PSD& psd, double lambdaM, cplx relativeIndex,
                                           int nTheta, double mediumIndex, int nRadii) {
    if (psd.kind == PSDKind::Monodisperse) {
        // psdRawShape is identically zero for a delta distribution; handle the exact
        // single-radius case directly (mirrors polydisperseMie).
        return miePhaseFunction(psd.r0M, lambdaM, relativeIndex, nTheta, mediumIndex);
    }
    PhaseFunction ph;
    ph.kind = PhaseKind::MieTable;
    int nt = std::max(8, nTheta);
    PSDQuadrature q = psdQuadrature(psd, std::max(8, nRadii));
    if (!(q.normalization > 0.0)) return isotropicPhase();
    double k = 2.0 * kPi * mediumIndex / lambdaM;
    std::vector<double> s11sum(static_cast<size_t>(nt), 0.0);
    std::vector<double> muGrid;
    for (size_t j = 0; j < q.r.size(); ++j) {
        double r = q.r[j];
        double w = psdRawShape(psd, r) * q.w[j];
        if (!(w > 0.0)) continue;
        MieAngularResult m = mieAngular(r, lambdaM, relativeIndex, nt, mediumIndex);
        for (int a = 0; a < nt; ++a) {
            double s11 = 0.5 * (std::norm(m.S1[static_cast<size_t>(a)]) +
                                std::norm(m.S2[static_cast<size_t>(a)]));
            s11sum[static_cast<size_t>(a)] += w * s11;
        }
        if (muGrid.empty()) {
            muGrid.resize(static_cast<size_t>(nt));
            for (int a = 0; a < nt; ++a)
                muGrid[static_cast<size_t>(nt - 1 - a)] = m.cosTheta[static_cast<size_t>(a)];
        }
    }
    ph.mu = muGrid;
    ph.P.resize(static_cast<size_t>(nt));
    for (int a = 0; a < nt; ++a)
        ph.P[static_cast<size_t>(a)] = s11sum[static_cast<size_t>(nt - 1 - a)] / (k * k);
    finalizePhaseTable(ph);
    double num = 0.0, den = 0.0;
    for (int i = 0; i + 1 < nt; ++i) {
        double dmu = ph.mu[static_cast<size_t>(i + 1)] - ph.mu[static_cast<size_t>(i)];
        num += 0.5 * (ph.mu[static_cast<size_t>(i)] * ph.P[static_cast<size_t>(i)] +
                      ph.mu[static_cast<size_t>(i + 1)] * ph.P[static_cast<size_t>(i + 1)]) * dmu;
        den += 0.5 * (ph.P[static_cast<size_t>(i)] + ph.P[static_cast<size_t>(i + 1)]) * dmu;
    }
    ph.g = den > 0.0 ? num / den : 0.0;
    return ph;
}


// ============================================================================
// 4. Rainbow: geometric caustic, Fresnel polarization, Airy fold-caustic
// ============================================================================
namespace {
struct RainbowRay2D {
    double P[2] = {0.0, 0.0};   // exit point (unit sphere radius)
    double d[2] = {0.0, 0.0};   // outgoing direction (x, z)
    double path = 0.0;          // optical path length in units of radius
    double ampS = 1.0, ampP = 1.0; // Fresnel field amplitude products
    double thetaS = 0.0;        // signed scattering angle atan2(d_x, d_z)
    double antiAngle = 0.0;     // angle from anti-solar point, in [0,pi]
};

// 2D ray through a unit sphere with internalReflections = 1 (primary) or 2
// (secondary).  Fresnel amplitudes are the exact field coefficients (real for
// sub-critical incidence) at entry, each internal reflection, and exit.
RainbowRay2D rainbowRay(double n, double i, int internalReflections) {
    RainbowRay2D out;
    double si = std::sin(i), ci = std::cos(i);
    double sr = std::clamp(si / n, -1.0, 1.0);
    double r = std::asin(sr);
    double cr = std::cos(r);
    double Px = si, Pz = -ci;
    // refracted direction inside: angle (r - i) from +z
    double ux = -std::sin(i - r), uz = std::cos(i - r);
    double airIn = 1.0 - ci;
    double internal = 0.0;
    // Exact transmission amplitudes (real, lossless) for entry 1 -> n:
    double ampS = 2.0 * ci / (ci + n * cr);
    double ampP = 2.0 * ci / (n * ci + cr);
    for (int k = 0; k < internalReflections; ++k) {
        Px += 2.0 * cr * ux;
        Pz += 2.0 * cr * uz;
        internal += 2.0 * cr;
        double nx = Px, nz = Pz;
        double dot = ux * nx + uz * nz;
        ux -= 2.0 * dot * nx;
        uz -= 2.0 * dot * nz;
        // internal reflection n -> 1 at incidence angle r
        double rs = (n * cr - ci) / (n * cr + ci);
        double rp = (cr - n * ci) / (cr + n * ci);
        ampS *= rs;
        ampP *= rp;
    }
    Px += 2.0 * cr * ux;
    Pz += 2.0 * cr * uz;
    internal += 2.0 * cr;
    // exit transmission n -> 1 at incidence angle r
    double ts = 2.0 * n * cr / (n * cr + ci);
    double tp = 2.0 * n * cr / (cr + n * ci);
    ampS *= ts;
    ampP *= tp;
    // Snell at exit: tangent component n * sin r = sin i
    double nx = Px, nz = Pz;
    double tx = -nz, tz = nx;
    double ut = ux * tx + uz * tz;
    if (ut < 0.0) { tx = -tx; tz = -tz; ut = -ut; }
    double sinOut = n * std::fabs(ut);
    double cosOut = std::sqrt(std::max(0.0, 1.0 - sinOut * sinOut));
    double dx = sinOut * tx + cosOut * nx;
    double dz = sinOut * tz + cosOut * nz;
    out.P[0] = Px; out.P[1] = Pz;
    out.d[0] = dx; out.d[1] = dz;
    out.path = airIn + n * internal;
    out.ampS = ampS; out.ampP = ampP;
    out.thetaS = std::atan2(dx, dz);
    out.antiAngle = kPi - std::fabs(out.thetaS);
    return out;
}

double rainbowAntiAngle(double n, double i, int k) { return rainbowRay(n, i, k).antiAngle; }

// Eikonal phase for the far-field direction thetaS (signed scattering angle).
double rainbowEikonal(double n, double i, int k, double thetaS) {
    RainbowRay2D r = rainbowRay(n, i, k);
    return r.path - (r.P[0] * std::sin(thetaS) + r.P[1] * std::cos(thetaS));
}

struct RainbowGeometry {
    double incidenceRad = 0.0;
    double refractionRad = 0.0;
    double antiAngleRad = 0.0;
    double thetaS = 0.0;
    RainbowRay2D ray;
};

RainbowGeometry rainbowGeometry(double n, int internalReflections) {
    RainbowGeometry g;
    n = std::max(n, 1.0000001);
    int k = (internalReflections == 2) ? 2 : 1;
    // Scan for the extremum of antiAngle: maximum for primary, minimum for secondary.
    int N = 20000;
    double bestI = 0.0, bestVal = (k == 1) ? -1e9 : 1e9;
    for (int j = 1; j < N; ++j) {
        double i = (0.5 * kPi) * static_cast<double>(j) / N;
        double sr = std::sin(i) / n;
        if (sr >= 1.0) continue;
        double val = rainbowAntiAngle(n, i, k);
        if ((k == 1 && val > bestVal) || (k == 2 && val < bestVal)) {
            bestVal = val; bestI = i;
        }
    }
    // Golden-section refinement around bestI.
    double lo = std::max(1e-6, bestI - 0.5 * kPi / N * 4.0);
    double hi = std::min(0.5 * kPi - 1e-6, bestI + 0.5 * kPi / N * 4.0);
    for (int it = 0; it < 80; ++it) {
        double m1 = lo + (hi - lo) * 0.3819660112501051;
        double m2 = hi - (hi - lo) * 0.3819660112501051;
        double v1 = rainbowAntiAngle(n, m1, k);
        double v2 = rainbowAntiAngle(n, m2, k);
        bool better1 = (k == 1) ? (v1 > v2) : (v1 < v2);
        if (better1) hi = m2; else lo = m1;
    }
    double i = 0.5 * (lo + hi);
    g.incidenceRad = i;
    g.refractionRad = std::asin(std::clamp(std::sin(i) / n, -1.0, 1.0));
    g.ray = rainbowRay(n, i, k);
    g.antiAngleRad = g.ray.antiAngle;
    g.thetaS = g.ray.thetaS;
    return g;
}
} // namespace

RainbowBow rainbowBow(double refractiveIndex, int internalReflections) {
    RainbowBow bow;
    int k = (internalReflections == 2) ? 2 : 1;
    RainbowGeometry g = rainbowGeometry(refractiveIndex, k);
    bow.geometricAngleRad = g.antiAngleRad;
    bow.incidenceAngleRad = g.incidenceRad;
    bow.refractionAngleRad = g.refractionRad;
    bow.intensityS = g.ray.ampS * g.ray.ampS;
    bow.intensityP = g.ray.ampP * g.ray.ampP;
    double sum = bow.intensityS + bow.intensityP;
    bow.polarization = sum > 0.0 ? (bow.intensityS - bow.intensityP) / sum : 0.0;
    return bow;
}

RainbowDispersion rainbowDispersed(Material material, double lambdaRedM, double lambdaVioletM) {
    RainbowDispersion d;
    OpticalConstants red = refractiveIndex(material, lambdaRedM);
    OpticalConstants violet = refractiveIndex(material, lambdaVioletM);
    d.primaryRed = rainbowBow(red.n, 1);
    d.primaryViolet = rainbowBow(violet.n, 1);
    d.secondaryRed = rainbowBow(red.n, 2);
    d.secondaryViolet = rainbowBow(violet.n, 2);
    d.primaryPrimaryAngleRedRad = d.primaryRed.geometricAngleRad;
    d.primaryPrimaryAngleVioletRad = d.primaryViolet.geometricAngleRad;
    d.secondaryAngleRedRad = d.secondaryRed.geometricAngleRad;
    d.secondaryAngleVioletRad = d.secondaryViolet.geometricAngleRad;
    d.primaryDispersionRad = d.primaryViolet.geometricAngleRad - d.primaryRed.geometricAngleRad;
    d.secondaryDispersionRad = d.secondaryViolet.geometricAngleRad - d.secondaryRed.geometricAngleRad;
    return d;
}

double airyAi(double x) {
    if (x > 6.0) {
        double zeta = (2.0 / 3.0) * x * std::sqrt(x);
        double corr = 1.0 - 5.0 / (72.0 * zeta);
        return (1.0 / (2.0 * std::sqrt(kPi))) * std::pow(x, -0.25) * std::exp(-zeta) * corr;
    }
    if (x < -6.0) {
        double y = -x;
        double zeta = (2.0 / 3.0) * y * std::sqrt(y);
        return (1.0 / std::sqrt(kPi)) * std::pow(y, -0.25) * std::sin(zeta + 0.25 * kPi);
    }
    // Taylor series: Ai(x) = c1 f(x) - c2 g(x)
    const double c1 = 0.35502805388781723926;
    const double c2 = 0.25881940379280679841;
    double x3 = x * x * x;
    double f = 1.0, termF = 1.0;
    double g = x, termG = x;
    for (int k = 1; k <= 30; ++k) {
        termF *= x3 / ((3.0 * k) * (3.0 * k - 1.0));
        termG *= x3 / ((3.0 * k + 1.0) * (3.0 * k));
        f += termF;
        g += termG;
    }
    return c1 * f - c2 * g;
}

double rainbowAiryZ(double refractiveIndex, double radiusM, double lambdaM,
                    int internalReflections, double angleFromAntiSolarRad) {
    int k = (internalReflections == 2) ? 2 : 1;
    RainbowGeometry g = rainbowGeometry(refractiveIndex, k);
    double ir = g.incidenceRad;
    double th = g.thetaS;
    double h = 1e-4;
    double Sm2 = rainbowEikonal(refractiveIndex, ir - 2 * h, k, th);
    double Sm1 = rainbowEikonal(refractiveIndex, ir - h, k, th);
    double Sp1 = rainbowEikonal(refractiveIndex, ir + h, k, th);
    double Sp2 = rainbowEikonal(refractiveIndex, ir + 2 * h, k, th);
    double S3 = (Sp2 - 2.0 * Sp1 + 2.0 * Sm1 - Sm2) / (2.0 * h * h * h);
    double Sit = -g.ray.P[0] * std::cos(th) + g.ray.P[1] * std::sin(th);
    double K = 2.0 * kPi * radiusM / std::max(lambdaM, 1e-15);
    double c3 = std::cbrt(S3);
    if (std::fabs(c3) < 1e-12) return 0.0;
    double C = std::pow(K * 0.5, 2.0 / 3.0) * Sit / c3;
    double angleSign = (th < 0.0) ? 1.0 : -1.0;
    return C * angleSign * (angleFromAntiSolarRad - g.antiAngleRad);
}

double rainbowAiryIntensity(double refractiveIndex, double radiusM, double lambdaM,
                            int internalReflections, double angleFromAntiSolarRad) {
    double z = rainbowAiryZ(refractiveIndex, radiusM, lambdaM, internalReflections,
                            angleFromAntiSolarRad);
    double a = airyAi(z);
    return a * a;
}

double rainbowAiryPeakAngle(double refractiveIndex, double radiusM, double lambdaM,
                            int internalReflections) {
    int k = (internalReflections == 2) ? 2 : 1;
    RainbowBow bow = rainbowBow(refractiveIndex, k);
    double alpha = bow.geometricAngleRad;
    // z(alpha) linear; solve for z = -1.0187929716 (first maximum of Ai on the bright side).
    double z0 = rainbowAiryZ(refractiveIndex, radiusM, lambdaM, k, alpha);
    double dz = rainbowAiryZ(refractiveIndex, radiusM, lambdaM, k, alpha + 1e-5) - z0;
    if (std::fabs(dz) < 1e-18) return alpha;
    double slope = dz / 1e-5;
    return alpha + (-1.0187929716 - z0) / slope;
}

// ============================================================================
// 5. CIE 1931 2-degree colour matching functions (380..780 nm, 5 nm)
// ============================================================================
// Source: CIE 1931 2-degree standard observer, Commission Internationale de
// l'Eclairage Proceedings (1931); table as published in G. Wyszecki and
// W. S. Stiles, "Color Science: Concepts and Methods, Quantitative Data and
// Formulae", 2nd ed., Wiley (1982), Table I(3.3.1), 380-780 nm at 5 nm.
// Sums of xbar, ybar, zbar over this table are equal to 1.4e-4, so equal-energy
// white maps to x = y = 1/3 exactly (within table rounding).
static const CIECMF kCIE1931[81] = {
    {380, 0.001368, 0.000039, 0.006450}, {385, 0.002236, 0.000064, 0.010550},
    {390, 0.004243, 0.000120, 0.020050}, {395, 0.007650, 0.000217, 0.036210},
    {400, 0.014310, 0.000396, 0.067850}, {405, 0.023190, 0.000640, 0.110200},
    {410, 0.043510, 0.001210, 0.207400}, {415, 0.077630, 0.002180, 0.371300},
    {420, 0.134380, 0.004000, 0.645600}, {425, 0.214770, 0.007300, 1.039050},
    {430, 0.283900, 0.011600, 1.385600}, {435, 0.328500, 0.016840, 1.622960},
    {440, 0.348280, 0.023000, 1.747060}, {445, 0.348060, 0.029800, 1.782600},
    {450, 0.336200, 0.038000, 1.772110}, {455, 0.318700, 0.048000, 1.744100},
    {460, 0.290800, 0.060000, 1.669200}, {465, 0.251100, 0.073900, 1.528100},
    {470, 0.195360, 0.090980, 1.287640}, {475, 0.142100, 0.112600, 1.041900},
    {480, 0.095640, 0.139020, 0.812950}, {485, 0.057950, 0.169300, 0.616200},
    {490, 0.032010, 0.208020, 0.465180}, {495, 0.014700, 0.258600, 0.353300},
    {500, 0.004900, 0.323000, 0.272000}, {505, 0.002400, 0.407300, 0.212300},
    {510, 0.009300, 0.503000, 0.158200}, {515, 0.029100, 0.608200, 0.111700},
    {520, 0.063270, 0.710000, 0.078250}, {525, 0.109600, 0.793200, 0.057250},
    {530, 0.165500, 0.862000, 0.042160}, {535, 0.225750, 0.914850, 0.029840},
    {540, 0.290400, 0.954000, 0.020300}, {545, 0.359700, 0.980300, 0.013400},
    {550, 0.433450, 0.994950, 0.008750}, {555, 0.512050, 1.000000, 0.005750},
    {560, 0.594500, 0.995000, 0.003900}, {565, 0.678400, 0.978600, 0.002750},
    {570, 0.762100, 0.952000, 0.002100}, {575, 0.842500, 0.915400, 0.001800},
    {580, 0.916300, 0.870000, 0.001650}, {585, 0.978600, 0.816300, 0.001400},
    {590, 1.026300, 0.757000, 0.001100}, {595, 1.056700, 0.694900, 0.001000},
    {600, 1.062200, 0.631000, 0.000800}, {605, 1.045600, 0.566800, 0.000600},
    {610, 1.002600, 0.503000, 0.000340}, {615, 0.938400, 0.441200, 0.000240},
    {620, 0.854450, 0.381000, 0.000190}, {625, 0.751400, 0.321000, 0.000100},
    {630, 0.642400, 0.265000, 0.000050}, {635, 0.541900, 0.217000, 0.000030},
    {640, 0.447900, 0.175000, 0.000020}, {645, 0.360800, 0.138200, 0.000010},
    {650, 0.283500, 0.107000, 0.000000}, {655, 0.218700, 0.081600, 0.000000},
    {660, 0.164900, 0.061000, 0.000000}, {665, 0.121200, 0.044580, 0.000000},
    {670, 0.087400, 0.032000, 0.000000}, {675, 0.063600, 0.023200, 0.000000},
    {680, 0.046770, 0.017000, 0.000000}, {685, 0.032900, 0.011920, 0.000000},
    {690, 0.022700, 0.008210, 0.000000}, {695, 0.015840, 0.005723, 0.000000},
    {700, 0.011359, 0.004102, 0.000000}, {705, 0.008111, 0.002929, 0.000000},
    {710, 0.005790, 0.002091, 0.000000}, {715, 0.004109, 0.001484, 0.000000},
    {720, 0.002899, 0.001047, 0.000000}, {725, 0.002049, 0.000740, 0.000000},
    {730, 0.001440, 0.000520, 0.000000}, {735, 0.001000, 0.000361, 0.000000},
    {740, 0.000690, 0.000249, 0.000000}, {745, 0.000476, 0.000172, 0.000000},
    {750, 0.000332, 0.000120, 0.000000}, {755, 0.000235, 0.000085, 0.000000},
    {760, 0.000166, 0.000060, 0.000000}, {765, 0.000117, 0.000042, 0.000000},
    {770, 0.000083, 0.000030, 0.000000}, {775, 0.000059, 0.000021, 0.000000},
    {780, 0.000042, 0.000015, 0.000000}
};
const CIECMF* cie1931Table() { return kCIE1931; }
int cie1931Count() { return 81; }

double planckSpectralRadiance(double wavelengthM, double temperatureK) {
    if (!(wavelengthM > 0.0) || !(temperatureK > 0.0)) return 0.0;
    const double h = Constants::hPlanck, c = Constants::c, kB = Constants::kB;
    double x = h * c / (wavelengthM * kB * temperatureK);
    if (x > 700.0) return 0.0;
    return (2.0 * h * c * c / std::pow(wavelengthM, 5.0)) / std::expm1(x);
}

XYZ cieXYZFromSpectrum(const std::vector<double>& lambdaM, const std::vector<double>& radiance) {
    XYZ out;
    size_t n = std::min(lambdaM.size(), radiance.size());
    if (n == 0) return out;
    for (int k = 0; k < 81; ++k) {
        double lam = kCIE1931[k].lambdaNm * 1e-9;
        double L = 0.0;
        if (lam <= lambdaM[0]) {
            if (lam == lambdaM[0]) L = radiance[0];
            else continue;
        } else if (lam >= lambdaM[n - 1]) {
            if (lam == lambdaM[n - 1]) L = radiance[n - 1];
            else continue;
        } else {
            size_t lo = 0, hi = n - 1;
            while (hi - lo > 1) {
                size_t mid = (lo + hi) / 2;
                if (lambdaM[mid] <= lam) lo = mid; else hi = mid;
            }
            double t = (lam - lambdaM[lo]) / std::max(lambdaM[hi] - lambdaM[lo], 1e-30);
            L = radiance[lo] * (1.0 - t) + radiance[hi] * t;
        }
        double dl = 5e-9;
        out.X += L * kCIE1931[k].xbar * dl;
        out.Y += L * kCIE1931[k].ybar * dl;
        out.Z += L * kCIE1931[k].zbar * dl;
    }
    return out;
}

XYZ cieXYZBlackbody(double temperatureK, double lambdaMinM, double lambdaMaxM) {
    std::vector<double> lam, rad;
    int n = 161; // 2.5 nm over 380..780 when defaults are used; general fallback below
    double l0 = lambdaMinM, l1 = lambdaMaxM;
    if (std::fabs(l0 - 380e-9) < 1e-12 && std::fabs(l1 - 780e-9) < 1e-12) {
        n = 161;
    } else {
        n = std::max(2, static_cast<int>((l1 - l0) / 2.5e-9) + 1);
    }
    lam.resize(static_cast<size_t>(n));
    rad.resize(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
        double l = l0 + (l1 - l0) * static_cast<double>(i) / (n - 1);
        lam[static_cast<size_t>(i)] = l;
        rad[static_cast<size_t>(i)] = planckSpectralRadiance(l, temperatureK);
    }
    return cieXYZFromSpectrum(lam, rad);
}

XYZ cieXYZEqualEnergy() {
    XYZ out;
    double dl = 5e-9;
    for (int k = 0; k < 81; ++k) {
        out.X += kCIE1931[k].xbar * dl;
        out.Y += kCIE1931[k].ybar * dl;
        out.Z += kCIE1931[k].zbar * dl;
    }
    return out;
}

void xyzToChromaticity(const XYZ& c, double& x, double& y) {
    double s = c.X + c.Y + c.Z;
    if (!(s > 0.0)) { x = y = 0.0; return; }
    x = c.X / s;
    y = c.Y / s;
}


// ============================================================================
// 6. Radiative transfer: analytic two-stream, medium grid, surface BRDF, MC
// ============================================================================
// Schuster-Schwarzschild two-stream closure (mu = 1/2) for diffuse isotropic
// illumination.  It conserves energy exactly (R+T+A=1) and reproduces the
// absorption-limited transmittance exp(-2 sigma_t L); the R/T partition is
// closure-limited (for an albedo 0.833 slab the MC transport split differs by
// ~0.05 from this two-stream model while total escape and absorption agree to
// ~0.01 -- see tools/physics/spectral_rt_test.cpp).
TwoStreamFlux twoStreamDiffuseIsotropic(double sigmaA, double sigmaS, double thicknessM) {
    TwoStreamFlux f;
    double a = std::max(sigmaA, 0.0);
    double s = std::max(sigmaS, 0.0);
    double L = std::max(thicknessM, 0.0);
    double sigT = a + s;
    double tau = sigT * L;
    if (!(tau > 1e-15)) { f.transmittance = 1.0; return f; }
    double omega = std::clamp(s / sigT, 0.0, 1.0);
    // Two-stream coefficients with mu = 1/2: A = 2 - omega, lambda = 2 sqrt(1-omega).
    // Write u = sqrt(1 - omega) = lambda/2 so A = 1 + u^2 and the textbook solution
    //   R = omega (e^{2 lambda tau} - 1) / [(A+lambda) e^{2 lambda tau} - (A-lambda)]
    //   T = 2 lambda e^{lambda tau} / [(A+lambda) e^{2 lambda tau} - (A-lambda)]
    // is multiplied through by e^{-2 lambda tau}:
    //   D' = (A+lambda) - (A-lambda) e^{-2 lambda tau}
    //      = 4 u + (1-u)^2 (1 - e^{-4 u tau})       (cancellation-free form)
    //   R = omega (1 - e^{-4 u tau}) / D'
    //   T = 4 u e^{-2 u tau} / D'
    // Every exponential has a non-positive argument, so tau -> infinity (and tau large
    // enough that 2 lambda tau > 709) yields the finite semi-infinite limit
    //   R_inf = (1-u)/(1+u), T -> 0, A -> 2u/(1+u).
    double u2 = 1.0 - omega;
    if (!(u2 > 0.0)) {
        // Exact conservative limit (omega == 1, lambda -> 0, A = 1):
        // R = tau/(1 + tau), T = 1/(1 + tau), A = 0.
        if (!std::isfinite(tau)) {
            f.reflectance = 1.0;
            f.transmittance = 0.0;
            f.absorptance = 0.0;
            return f;
        }
        double denom = 1.0 + tau;
        f.reflectance = tau / denom;
        f.transmittance = 1.0 / denom;
        f.absorptance = std::clamp(1.0 - f.reflectance - f.transmittance, 0.0, 1.0);
        return f;
    }
    double u = std::sqrt(u2);
    double lambda = 2.0 * u;
    if (!std::isfinite(tau)) {
        double rInf = (1.0 - u) / (1.0 + u);
        f.reflectance = rInf;
        f.transmittance = 0.0;
        f.absorptance = 1.0 - rInf;
        return f;
    }
    double arg = 2.0 * lambda * tau; // = 4 u tau
    double oneMinusE;
    double expMinusLambdaTau;
    if (arg > 745.0) {
        oneMinusE = 1.0; // 1 - exp(-arg), exp underflows to 0
        expMinusLambdaTau = 0.0;
    } else {
        oneMinusE = -std::expm1(-arg);
        expMinusLambdaTau = std::exp(-lambda * tau);
    }
    double omu = 1.0 - u;
    double Dp = 4.0 * u + omu * omu * oneMinusE;
    f.reflectance = omega * oneMinusE / Dp;
    f.transmittance = 2.0 * lambda * expMinusLambdaTau / Dp;
    f.absorptance = std::clamp(1.0 - f.reflectance - f.transmittance, 0.0, 1.0);
    return f;
}

MediumGrid::MediumGrid() { setUniform(0.0, 0.0, 1.0, 1.0, 1.0); }

void MediumGrid::resize(int nx_, int ny_, int nz_, double lx_, double ly_, double lz_) {
    nx = std::max(1, nx_);
    ny = std::max(1, ny_);
    nz = std::max(1, nz_);
    lx = std::max(lx_, 1e-9);
    ly = std::max(ly_, 1e-9);
    lz = std::max(lz_, 1e-9);
    size_t n = static_cast<size_t>(nx) * ny * nz;
    sigmaA.assign(n, 0.0);
    sigmaS.assign(n, 0.0);
    phaseIndex.assign(n, 0);
    majorantSigmaT = 0.0;
}
void MediumGrid::setUniform(double sigmaAValue, double sigmaSValue, double lx_, double ly_, double lz_) {
    resize(1, 1, 1, lx_, ly_, lz_);
    sigmaA[0] = std::max(0.0, sigmaAValue);
    sigmaS[0] = std::max(0.0, sigmaSValue);
    phaseIndex[0] = 0;
    majorantSigmaT = sigmaA[0] + sigmaS[0];
}
void MediumGrid::setZProfile(const std::vector<double>& a, const std::vector<double>& s,
                             double lx_, double ly_, double lz_) {
    int n = static_cast<int>(std::min(a.size(), s.size()));
    if (n <= 0) {
        // Guard empty profile inputs: zero coefficients in a single vertical layer.
        setUniform(0.0, 0.0, lx_, ly_, lz_);
        return;
    }
    resize(1, 1, n, lx_, ly_, lz_);
    for (int k = 0; k < n; ++k) {
        sigmaA[static_cast<size_t>(k)] = std::max(0.0, a[static_cast<size_t>(k)]);
        sigmaS[static_cast<size_t>(k)] = std::max(0.0, s[static_cast<size_t>(k)]);
        phaseIndex[static_cast<size_t>(k)] = 0;
    }
    majorantSigmaT = computeMajorant();
}
int MediumGrid::cellIndex(double x, double y, double z) const {
    double fx = x / lx * nx;
    double fy = y / ly * ny;
    int ix = static_cast<int>(std::floor(fx)) % nx;
    int iy = static_cast<int>(std::floor(fy)) % ny;
    if (ix < 0) ix += nx;
    if (iy < 0) iy += ny;
    int iz = static_cast<int>(std::floor(z / lz * nz));
    iz = std::clamp(iz, 0, nz - 1);
    return (iz * ny + iy) * nx + ix;
}
double MediumGrid::sigmaAAt(double x, double y, double z) const { return sigmaA[static_cast<size_t>(cellIndex(x, y, z))]; }
double MediumGrid::sigmaSAt(double x, double y, double z) const { return sigmaS[static_cast<size_t>(cellIndex(x, y, z))]; }
double MediumGrid::sigmaTAt(double x, double y, double z) const {
    size_t i = static_cast<size_t>(cellIndex(x, y, z));
    return sigmaA[i] + sigmaS[i];
}
int MediumGrid::phaseAt(double x, double y, double z) const { return phaseIndex[static_cast<size_t>(cellIndex(x, y, z))]; }
double MediumGrid::computeMajorant() const {
    double m = 0.0;
    for (size_t i = 0; i < sigmaA.size(); ++i) m = std::max(m, sigmaA[i] + sigmaS[i]);
    return m;
}
bool MediumGrid::isUniform() const {
    if (sigmaA.size() <= 1) return true;
    double a0 = sigmaA[0], s0 = sigmaS[0];
    int p0 = phaseIndex[0];
    for (size_t i = 1; i < sigmaA.size(); ++i) {
        if (sigmaA[i] != a0 || sigmaS[i] != s0 || phaseIndex[i] != p0) return false;
    }
    return true;
}

namespace {
inline double dot3(const double a[3], const double b[3]) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}
inline void normalize3(double v[3]) {
    double n = std::sqrt(dot3(v, v));
    if (n > 1e-30) { v[0] /= n; v[1] /= n; v[2] /= n; }
    else { v[0] = 0.0; v[1] = 0.0; v[2] = -1.0; }
}
void wrapXY(const MediumGrid& g, double& x, double& y) {
    x -= g.lx * std::floor(x / g.lx);
    y -= g.ly * std::floor(y / g.ly);
    if (x < 0.0) x += g.lx;
    if (y < 0.0) y += g.ly;
    if (x >= g.lx) x -= g.lx;
    if (y >= g.ly) y -= g.ly;
}
void rotateAround(const double d[3], double mu, double phi, double out[3]) {
    double t1[3], t2[3];
    if (std::fabs(d[2]) < 0.999) {
        t1[0] = -d[1]; t1[1] = d[0]; t1[2] = 0.0; // cross(up, d) with up=(0,0,1)
    } else {
        // d ~ +/-z: any vector in the xy-plane is perpendicular; use (0,1,0)
        t1[0] = 0.0; t1[1] = 1.0; t1[2] = 0.0;
    }
    normalize3(t1);
    // t2 = cross(d, t1)
    t2[0] = d[1] * t1[2] - d[2] * t1[1];
    t2[1] = d[2] * t1[0] - d[0] * t1[2];
    t2[2] = d[0] * t1[1] - d[1] * t1[0];
    normalize3(t2);
    double s = std::sqrt(std::max(0.0, 1.0 - mu * mu));
    double cp = std::cos(phi), sp = std::sin(phi);
    for (int i = 0; i < 3; ++i) out[i] = mu * d[i] + s * (cp * t1[i] + sp * t2[i]);
    normalize3(out);
}
struct Rng {
    uint64_t state;
    explicit Rng(uint64_t seed) : state(seed ? seed : 0x9e3779b97f4a7c15ULL) {}
    uint64_t next() {
        uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    double u() { return static_cast<double>(next() >> 11) * (1.0 / 9007199254740992.0); }
};
double fresnelUnpolarizedCos(cplx ior, double cosI) {
    double c = std::clamp(cosI, 0.0, 1.0);
    FresnelResult f = fresnelComplex(cplx(1.0, 0.0), ior, std::acos(c));
    return f.Runpolarized;
}
double ggxG1(double vz, double a2) {
    return 2.0 * vz / std::max(vz + std::sqrt(a2 + (1.0 - a2) * vz * vz), 1e-30);
}
double ggxSpecularEval(const SurfaceBRDF& s, const double wi[3], const double wo[3]) {
    if (wi[2] <= 0.0 || wo[2] <= 0.0) return 0.0;
    double h[3] = {wi[0] + wo[0], wi[1] + wo[1], wi[2] + wo[2]};
    double hn = std::sqrt(dot3(h, h));
    if (!(hn > 1e-30)) return 0.0;
    for (int i = 0; i < 3; ++i) h[i] /= hn;
    double a = std::max(s.roughness, 1e-4);
    double a2 = a * a;
    double hz2 = h[2] * h[2];
    double den = hz2 * (a2 - 1.0) + 1.0;
    double D = a2 / (kPi * den * den);
    double G = ggxG1(wi[2], a2) * ggxG1(wo[2], a2);
    double cosIH = std::clamp(dot3(wi, h), 0.0, 1.0);
    double F = fresnelUnpolarizedCos(s.ior, cosIH);
    return D * G * F / std::max(4.0 * wi[2] * wo[2], 1e-30);
}
// Solid-angle pdf of the GGX half-vector sampling procedure (reflection mapping
// p(wo) = D(h) cos(theta_h) / (4 (wi . h))) for the specular lobe of the mixture.
double ggxSpecularPdf(const SurfaceBRDF& s, const double wi[3], const double wo[3]) {
    if (wi[2] <= 0.0 || wo[2] <= 0.0) return 0.0;
    double h[3] = {wi[0] + wo[0], wi[1] + wo[1], wi[2] + wo[2]};
    double hn = std::sqrt(dot3(h, h));
    if (!(hn > 1e-30)) return 0.0;
    for (int i = 0; i < 3; ++i) h[i] /= hn;
    double wih = dot3(wi, h);
    if (!(wih > 1e-12)) return 0.0;
    double a = std::max(s.roughness, 1e-4);
    double a2 = a * a;
    double hz = h[2];
    double den = hz * hz * (a2 - 1.0) + 1.0;
    double D = a2 / (kPi * den * den);
    double pdfH = D * hz; // D(h) cos(theta_h) in solid angle of h
    return pdfH / (4.0 * wih);
}
} // namespace

double SurfaceBRDF::eval(const double wi[3], const double wo[3]) const {
    if (wi[2] <= 0.0 || wo[2] <= 0.0) return 0.0;
    switch (kind) {
        case SurfaceKind::Black:
        case SurfaceKind::Transparent:
            return 0.0;
        case SurfaceKind::Lambertian:
            return albedo / kPi;
        case SurfaceKind::SmoothFresnel:
            return 0.0;
        case SurfaceKind::GGX:
        default: {
            double ws = std::clamp(specularWeight, 0.0, 1.0);
            double wd = 1.0 - ws;
            double diff = wd * albedo / kPi;
            double spec = ws * ggxSpecularEval(*this, wi, wo);
            return diff + spec;
        }
    }
}

double SurfaceBRDF::sample(const double d[3], double u1, double u2, double u3, double wo[3]) const {
    wo[0] = 0.0; wo[1] = 0.0; wo[2] = 1.0;
    switch (kind) {
        case SurfaceKind::Black:
        case SurfaceKind::Transparent:
            return 0.0;
        case SurfaceKind::Lambertian: {
            double cz = std::sqrt(std::clamp(u2, 0.0, 1.0));
            double sz = std::sqrt(std::max(0.0, 1.0 - cz * cz));
            double phi = 2.0 * kPi * u1;
            wo[0] = sz * std::cos(phi); wo[1] = sz * std::sin(phi); wo[2] = cz;
            return albedo;
        }
        case SurfaceKind::SmoothFresnel: {
            double wi[3] = {-d[0], -d[1], -d[2]};
            double R = fresnelUnpolarizedCos(ior, wi[2]);
            wo[0] = d[0]; wo[1] = d[1]; wo[2] = -d[2];
            return R;
        }
        case SurfaceKind::GGX:
        default: {
            double ws = std::clamp(specularWeight, 0.0, 1.0);
            double wd = 1.0 - ws;
            double wi[3] = {-d[0], -d[1], -d[2]};
            if (!(wi[2] > 0.0)) return 0.0;
            if (ws >= 1.0 || (ws > 0.0 && u3 < ws)) {
                // Specular lobe: sample the GGX half-vector from D(h) cos(theta_h).
                double a = std::max(roughness, 1e-4);
                double a2 = a * a;
                double uu = std::clamp(u1, 0.0, 1.0 - 1e-12);
                double cosH = std::sqrt((1.0 - uu) / std::max(1.0 + (a2 - 1.0) * uu, 1e-12));
                double sinH = std::sqrt(std::max(0.0, 1.0 - cosH * cosH));
                double phi = 2.0 * kPi * u2;
                double h[3] = {sinH * std::cos(phi), sinH * std::sin(phi), cosH};
                double wih = dot3(wi, h);
                if (!(wih > 1e-12)) return 0.0;
                double woT[3];
                for (int i = 0; i < 3; ++i) woT[i] = 2.0 * wih * h[i] - wi[i];
                if (woT[2] <= 0.0) return 0.0;
                wo[0] = woT[0]; wo[1] = woT[1]; wo[2] = woT[2];
            } else {
                // Diffuse lobe: cosine-weighted hemisphere, pdf = cos(theta_o)/pi.
                double cz = std::sqrt(std::clamp(u2, 0.0, 1.0));
                double sz = std::sqrt(std::max(0.0, 1.0 - cz * cz));
                double phi = 2.0 * kPi * u1;
                wo[0] = sz * std::cos(phi); wo[1] = sz * std::sin(phi); wo[2] = cz;
            }
            if (!(wo[2] > 0.0)) return 0.0;
            // Two-lobe mixture estimator: the selected direction has mixture pdf
            // p_mix = ws p_GGX + wd p_diff; weight = f_r(wi,wo) cos(theta_o) / p_mix.
            // This uses the full SurfaceBRDF::eval (both lobes) and is unbiased for
            // any specularWeight in [0,1] (including the endpoints).
            double fMix = eval(wi, wo);
            double pdfDiff = wo[2] / kPi;
            double pdfSpec = ggxSpecularPdf(*this, wi, wo);
            double pdfMix = ws * pdfSpec + wd * pdfDiff;
            if (!(pdfMix > 1e-30)) return 0.0;
            return fMix * wo[2] / pdfMix;
        }
    }
}

namespace {
// Deterministic transmittance from an interior point to the top z = lz along dirUp
// (unit, dirUp[2] > 0), using exact piecewise-constant DDA on the grid.
double transmittanceToTop(const MediumGrid& g, double x, double y, double z,
                          const double dirUp[3]) {
    if (!(dirUp[2] > 1e-12)) return 0.0;
    if (g.isUniform()) {
        double st = g.sigmaA[0] + g.sigmaS[0];
        return std::exp(-st * std::max(0.0, g.lz - z) / dirUp[2]);
    }
    double sig = 0.0;
    double dx = g.lx / g.nx, dy = g.ly / g.ny, dz = g.lz / g.nz;
    int guard = 0;
    while (z < g.lz - 1e-14 && guard++ < 200000) {
        int ix = static_cast<int>(std::floor(x / dx)) % g.nx; if (ix < 0) ix += g.nx;
        int iy = static_cast<int>(std::floor(y / dy)) % g.ny; if (iy < 0) iy += g.ny;
        int iz = std::clamp(static_cast<int>(std::floor(z / dz)), 0, g.nz - 1);
        size_t idx = static_cast<size_t>((iz * g.ny + iy) * g.nx + ix);
        double st = g.sigmaA[idx] + g.sigmaS[idx];
        double distZ = (iz == g.nz - 1) ? (g.lz - z) : ((iz + 1) * dz - z);
        if (distZ < 0.0) distZ = 0.0;
        double distX = 1e300, distY = 1e300;
        if (std::fabs(dirUp[0]) > 1e-15) {
            if (dirUp[0] > 0.0) {
                double nextX = (ix == g.nx - 1) ? g.lx : (ix + 1) * dx;
                distX = std::max(0.0, (nextX - x) / dirUp[0]);
            } else {
                double prevX = ix * dx;
                distX = std::max(0.0, (x - prevX) / (-dirUp[0]));
            }
        }
        if (std::fabs(dirUp[1]) > 1e-15) {
            if (dirUp[1] > 0.0) {
                double nextY = (iy == g.ny - 1) ? g.ly : (iy + 1) * dy;
                distY = std::max(0.0, (nextY - y) / dirUp[1]);
            } else {
                double prevY = iy * dy;
                distY = std::max(0.0, (y - prevY) / (-dirUp[1]));
            }
        }
        double step = std::min(distZ, std::min(distX, distY));
        if (!(step > 1e-15)) step = 1e-15;
        sig += st * step;
        x += dirUp[0] * step; y += dirUp[1] * step; z += dirUp[2] * step;
        wrapXY(g, x, y);
        if (dirUp[0] < 0.0 && x == 0.0) x = g.lx * (1.0 - 1e-13);
        if (dirUp[1] < 0.0 && y == 0.0) y = g.ly * (1.0 - 1e-13);
        if (z > g.lz) z = g.lz;
    }
    return std::exp(-sig);
}
} // namespace

namespace {
// Apply the bottom surface interaction at z=0.  d points into the surface (d[2]<0).
// Returns true if the photon's history terminates (absorbed or RR-killed); otherwise
// updates d to the reflected/outgoing hemisphere direction and W/aPh for throughput.
bool surfaceFluxInteraction(const MCScene& scene, const MCFluxOptions& opt, Rng& rng,
                            MCFluxResult& res, double d[3], double& W, double& aPh, double& tPh) {
    if (scene.bottom.kind == SurfaceKind::Black) { aPh += W; return true; }
    if (scene.bottom.kind == SurfaceKind::Transparent) { tPh += W; return true; }
    double wo[3];
    double w = scene.bottom.sample(d, rng.u(), rng.u(), rng.u(), wo);
    double Wnew = W * w;
    aPh += W - Wnew; // absorbed weight; can be negative sample-wise for GGX but unbiased
    W = Wnew;
    res.nSurfaceReflections++;
    if (!(W > 1e-15)) return true;
    if (opt.useRussianRoulette && W < opt.rrThreshold) {
        double surv = W / opt.rrThreshold;
        if (rng.u() < surv) W = opt.rrThreshold;
        else { res.nRussianRouletteKills++; return true; }
    }
    d[0] = wo[0]; d[1] = wo[1]; d[2] = wo[2];
    return false;
}
} // namespace

MCFluxResult mcSlabFlux(const MCScene& scene, const MCFluxOptions& opt) {
    MCFluxResult res;
    const MediumGrid& g = scene.medium;
    int N = std::max(1, opt.nPhotons);
    res.nPhotons = N;
    Rng rng(opt.seed);
    double inc[3] = {opt.incidentDir[0], opt.incidentDir[1], opt.incidentDir[2]};
    normalize3(inc);
    if (inc[2] > -1e-9) { inc[0] = 0.0; inc[1] = 0.0; inc[2] = -1.0; }
    bool uniform = g.isUniform();
    // Recompute the majorant defensively: callers who edit cells manually (rather
    // than via setUniform/setZProfile) need not remember to refresh majorantSigmaT.
    double maj = uniform ? 0.0 : std::max(g.majorantSigmaT, g.computeMajorant());
    double sumR = 0.0, sumR2 = 0.0, sumT = 0.0, sumT2 = 0.0, sumA = 0.0;
    const double epsZ = 1e-7 * g.lz;
    for (int photon = 0; photon < N; ++photon) {
        double x = rng.u() * g.lx, y = rng.u() * g.ly, z = g.lz - epsZ;
        double d[3];
        if (opt.diffuseIncident) {
            double u1 = rng.u(), u2 = rng.u();
            double cz = std::sqrt(std::clamp(u1, 0.0, 1.0));
            double sz = std::sqrt(std::max(0.0, 1.0 - u1));
            double phi = 2.0 * kPi * u2;
            d[0] = sz * std::cos(phi); d[1] = sz * std::sin(phi); d[2] = -cz;
        } else {
            d[0] = inc[0]; d[1] = inc[1]; d[2] = inc[2];
        }
        double W = 1.0;
        double rPh = 0.0, tPh = 0.0, aPh = 0.0;
        bool terminal = false;
        for (int depth = 0; depth < opt.maxScatter + 8 && !terminal; ++depth) {
            double sBound;
            if (d[2] < -1e-15) sBound = (0.0 - z) / d[2];
            else if (d[2] > 1e-15) sBound = (g.lz - z) / d[2];
            else sBound = 1e300;
            if (sBound < 0.0) sBound = 0.0;
            bool atCollision = false;
            if (uniform) {
                double sigT = g.sigmaTAt(x, y, z);
                double s = (sigT > 1e-30)
                    ? -std::log(std::max(1.0 - rng.u(), 1e-300)) / sigT : 1e300;
                if (s >= sBound) {
                    x += d[0] * sBound; y += d[1] * sBound; z += d[2] * sBound;
                    wrapXY(g, x, y);
                    if (d[2] > 0.0) { rPh += W; terminal = true; break; }
                    z = 0.0;
                    if (surfaceFluxInteraction(scene, opt, rng, res, d, W, aPh, tPh)) {
                        terminal = true; break;
                    }
                    continue;
                }
                x += d[0] * s; y += d[1] * s; z += d[2] * s;
                wrapXY(g, x, y);
                atCollision = true;
            } else {
                double remaining = sBound;
                bool escaped = false;
                if (!(maj > 0.0)) {
                    x += d[0] * remaining; y += d[1] * remaining; z += d[2] * remaining;
                    wrapXY(g, x, y);
                    escaped = true;
                } else {
                    while (true) {
                        double st = -std::log(std::max(1.0 - rng.u(), 1e-300)) / maj;
                        if (st >= remaining) {
                            x += d[0] * remaining; y += d[1] * remaining; z += d[2] * remaining;
                            wrapXY(g, x, y);
                            escaped = true;
                            break;
                        }
                        x += d[0] * st; y += d[1] * st; z += d[2] * st;
                        wrapXY(g, x, y);
                        remaining -= st;
                        double sigT = g.sigmaTAt(x, y, z);
                        if (rng.u() * maj < sigT) { atCollision = true; break; }
                    }
                }
                if (escaped) {
                    if (d[2] > 0.0) { rPh += W; terminal = true; break; }
                    z = 0.0;
                    if (surfaceFluxInteraction(scene, opt, rng, res, d, W, aPh, tPh)) {
                        terminal = true; break;
                    }
                    continue;
                }
            }
            if (!atCollision) continue;
            double sigA = g.sigmaAAt(x, y, z), sigS = g.sigmaSAt(x, y, z);
            double sigT = sigA + sigS;
            if (!(sigT > 1e-30)) continue;
            double omega = sigS / sigT;
            double Wbefore = W;
            W *= omega;
            aPh += Wbefore - W;
            res.nScatterEvents++;
            if (!(W > 1e-15)) { terminal = true; break; }
            if (opt.useRussianRoulette && W < opt.rrThreshold) {
                double surv = W / opt.rrThreshold;
                if (rng.u() < surv) W = opt.rrThreshold;
                else { res.nRussianRouletteKills++; terminal = true; break; }
            }
            int pidx = g.phaseAt(x, y, z);
            double mu;
            if (pidx >= 0 && pidx < static_cast<int>(scene.phases.size()))
                mu = scene.phases[static_cast<size_t>(pidx)].sampleCosTheta(rng.u());
            else
                mu = 2.0 * rng.u() - 1.0;
            double phi = 2.0 * kPi * rng.u();
            double dn[3];
            rotateAround(d, mu, phi, dn);
            d[0] = dn[0]; d[1] = dn[1]; d[2] = dn[2];
        }
        sumR += rPh; sumR2 += rPh * rPh;
        sumT += tPh; sumT2 += tPh * tPh;
        sumA += aPh;
    }
    res.reflectance = sumR / N;
    res.transmittance = sumT / N;
    res.absorptance = sumA / N;
    double varR = std::max(0.0, sumR2 / N - res.reflectance * res.reflectance);
    double varT = std::max(0.0, sumT2 / N - res.transmittance * res.transmittance);
    res.reflectanceStdErr = std::sqrt(varR / N);
    res.transmittanceStdErr = std::sqrt(varT / N);
    return res;
}

MCRadianceResult mcRadiance(const MCScene& scene, double x0, double y0, double z0,
                            const double traceDir[3], const MCRadianceOptions& opt) {
    MCRadianceResult res;
    const MediumGrid& g = scene.medium;
    int N = std::max(1, opt.nSamples);
    res.samples = N;
    Rng rng(opt.seed);
    double td[3] = {traceDir[0], traceDir[1], traceDir[2]};
    normalize3(td);
    bool uniform = g.isUniform();
    // Defensive majorant recomputation (see mcSlabFlux).
    double maj = uniform ? 0.0 : std::max(g.majorantSigmaT, g.computeMajorant());
    double sun[3] = {opt.sunDir[0], opt.sunDir[1], opt.sunDir[2]};
    normalize3(sun);
    double toSun[3] = {-sun[0], -sun[1], -sun[2]};
    double sumL = 0.0, sumL2 = 0.0;
    const double epsZ = 1e-7 * g.lz;
    for (int sample = 0; sample < N; ++sample) {
        double x = x0, y = y0, z = z0;
        double d[3] = {td[0], td[1], td[2]};
        if (z >= g.lz && d[2] < 0.0) z = g.lz - epsZ;
        if (z <= 0.0 && d[2] > 0.0) z = std::min(epsZ, 0.5 * g.lz);
        wrapXY(g, x, y);
        double W = 1.0;
        double L = 0.0;
        for (int depth = 0; depth < opt.maxDepth; ++depth) {
            if (!(W > 1e-15)) break;
            double sBound;
            if (d[2] < -1e-15) sBound = (0.0 - z) / d[2];
            else if (d[2] > 1e-15) sBound = (g.lz - z) / d[2];
            else sBound = 1e300;
            if (sBound < 0.0) sBound = 0.0;
            bool atCollision = false;
            bool escapedTop = false;
            bool hitBottom = false;
            if (uniform) {
                double sigT = g.sigmaTAt(x, y, z);
                double s = (sigT > 1e-30)
                    ? -std::log(std::max(1.0 - rng.u(), 1e-300)) / sigT : 1e300;
                if (s >= sBound) {
                    x += d[0] * sBound; y += d[1] * sBound; z += d[2] * sBound;
                    wrapXY(g, x, y);
                    if (d[2] > 0.0) escapedTop = true; else hitBottom = true;
                } else {
                    x += d[0] * s; y += d[1] * s; z += d[2] * s;
                    wrapXY(g, x, y);
                    atCollision = true;
                }
            } else {
                double remaining = sBound;
                bool escaped = false;
                if (!(maj > 0.0)) {
                    x += d[0] * remaining; y += d[1] * remaining; z += d[2] * remaining;
                    wrapXY(g, x, y);
                    escaped = true;
                } else {
                    while (true) {
                        double st = -std::log(std::max(1.0 - rng.u(), 1e-300)) / maj;
                        if (st >= remaining) {
                            x += d[0] * remaining; y += d[1] * remaining; z += d[2] * remaining;
                            wrapXY(g, x, y);
                            escaped = true;
                            break;
                        }
                        x += d[0] * st; y += d[1] * st; z += d[2] * st;
                        wrapXY(g, x, y);
                        remaining -= st;
                        double sigT = g.sigmaTAt(x, y, z);
                        if (rng.u() * maj < sigT) { atCollision = true; break; }
                    }
                }
                if (escaped) {
                    if (d[2] > 0.0) escapedTop = true; else hitBottom = true;
                }
            }
            if (escapedTop) {
                L += W * opt.backgroundRadiance;
                res.backgroundHits++;
                break;
            }
            if (hitBottom) {
                z = 0.0;
                res.surfaceHits++;
                if (scene.bottom.kind == SurfaceKind::Transparent) break;
                if (opt.useNEE && opt.sunRadiance > 0.0 && toSun[2] > 0.0 &&
                    scene.bottom.kind != SurfaceKind::SmoothFresnel &&
                    scene.bottom.kind != SurfaceKind::Black) {
                    double woObs[3] = {-d[0], -d[1], -d[2]};
                    if (woObs[2] > 0.0) {
                        double fr = scene.bottom.eval(toSun, woObs);
                        if (fr > 0.0) {
                            double T = transmittanceToTop(g, x, y, 0.0, toSun);
                            L += W * opt.sunRadiance * T * fr * toSun[2];
                            res.neeContributions++;
                        }
                    }
                }
                if (scene.bottom.kind == SurfaceKind::Black) break;
                double wo[3];
                double w = scene.bottom.sample(d, rng.u(), rng.u(), rng.u(), wo);
                W *= w;
                if (!(W > 1e-15)) break;
                if (opt.useRussianRoulette && W < opt.rrThreshold) {
                    double surv = W / opt.rrThreshold;
                    if (rng.u() < surv) W = opt.rrThreshold;
                    else { res.rrKills++; break; }
                }
                d[0] = wo[0]; d[1] = wo[1]; d[2] = wo[2];
                continue;
            }
            if (!atCollision) continue;
            double sigA = g.sigmaAAt(x, y, z), sigS = g.sigmaSAt(x, y, z);
            double sigT = sigA + sigS;
            if (!(sigT > 1e-30)) continue;
            double omega = sigS / sigT;
            W *= omega;
            res.scatterEvents++;
            if (!(W > 1e-15)) break;
            int pidx = g.phaseAt(x, y, z);
            const PhaseFunction* ph = (pidx >= 0 && pidx < static_cast<int>(scene.phases.size()))
                ? &scene.phases[static_cast<size_t>(pidx)] : nullptr;
            if (opt.useNEE && opt.sunRadiance > 0.0 && toSun[2] > 0.0) {
                double T = transmittanceToTop(g, x, y, z, toSun);
                if (T > 0.0) {
                    double dOut[3] = {-d[0], -d[1], -d[2]}; // physical propagation toward observer
                    double cosSc = dot3(sun, dOut);
                    double Pval = ph ? ph->eval(cosSc) : 1.0 / (4.0 * kPi);
                    L += W * opt.sunRadiance * T * Pval;
                    res.neeContributions++;
                }
            }
            if (opt.useRussianRoulette && W < opt.rrThreshold) {
                double surv = W / opt.rrThreshold;
                if (rng.u() < surv) W = opt.rrThreshold;
                else { res.rrKills++; break; }
            }
            double mu = ph ? ph->sampleCosTheta(rng.u()) : (2.0 * rng.u() - 1.0);
            double phi = 2.0 * kPi * rng.u();
            double dn[3];
            rotateAround(d, mu, phi, dn);
            d[0] = dn[0]; d[1] = dn[1]; d[2] = dn[2];
        }
        sumL += L;
        sumL2 += L * L;
    }
    res.radiance = sumL / N;
    if (N > 1) {
        res.variance = std::max(0.0, (sumL2 - N * res.radiance * res.radiance) / (N - 1));
    } else {
        res.variance = 0.0;
    }
    res.stdErr = std::sqrt(res.variance / N);
    return res;
}

} // namespace tl::phys::srt
