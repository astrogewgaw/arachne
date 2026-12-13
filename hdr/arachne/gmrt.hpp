#ifndef ARACHNE_GMRT_HPP
#define ARACHNE_GMRT_HPP

/**
 * GMRT constants, from gmrtbeam (src/gmrtbeam/core.py).
 */
namespace arachne::gmrt {
  /** Speed of light (m/s). **/
  constexpr double CLIGHT = 299792458.0;

  /** Site: 19:05:47 N, 74:02:59 E (radians). **/
  constexpr double LATITUDE = (19.0 + 5.0 / 60.0 + 47.0 / 3600.0) * 0.017453292519943295;
  constexpr double LONGITUDE = (74.0 + 2.0 / 60.0 + 59.0 / 3600.0) * 0.017453292519943295;

  /** Diameter of a dish (m). **/
  constexpr double DISH = 45.0;

  /**
   * Antenna positions (m) relative to C02, in the local equatorial frame: Z to the pole,
   * X to the meridian at the equator, Y to the East. Bit i of a TGC antenna mask is antenna i;
   * bits 30 and 31 are placeholders (C07, S05) and are never used.
   */
  constexpr int NANTS = 30;
  constexpr const char* ANTNAMES[NANTS]
      = {"C00", "C01", "C02", "C03", "C04", "C05", "C06", "C08", "C09", "C10",
         "C11", "C12", "C13", "C14", "E02", "E03", "E04", "E05", "E06", "S01",
         "S02", "S03", "S04", "S06", "W01", "W02", "W03", "W04", "W05", "W06"};
  constexpr double ANTXYZ[NANTS][3] = {
      {6.95, 687.88, -20.04},          {13.25, 326.45, -40.35},
      {0.00, 0.00, 0.00},              {-51.20, -372.71, 133.59},
      {-51.01, -565.96, 123.43},       {79.12, 67.81, -246.59},
      {71.25, -31.43, -220.58},        {130.80, 280.68, -400.33},
      {48.61, 41.95, -151.65},         {191.35, -164.87, -587.49},
      {102.49, -603.25, -321.56},      {209.28, 174.85, -635.54},
      {368.67, -639.50, -1117.92},     {207.37, -473.69, -628.63},
      {-348.18, 2814.55, 953.67},      {-707.56, 4576.04, 1932.46},
      {-1037.59, 7780.57, 2903.29},    {-1177.96, 10199.90, 3343.20},
      {-1572.05, 12073.32, 4543.13},   {942.99, 633.96, -2805.93},
      {1452.91, -367.22, -4279.16},    {2184.63, 333.10, -6404.96},
      {3072.95, 947.79, -8979.50},     {4592.83, -369.09, -13382.48},
      {-201.35, -1591.95, 591.32},     {-482.34, -3099.44, 1419.39},
      {-991.46, -5200.01, 2899.11},    {-1733.91, -7039.06, 5067.53},
      {-2705.69, -8103.26, 7817.14},   {-3101.52, -11245.77, 8916.26},
  };

  /** uGMRT bands: frequency range (MHz) over which each band's primary-beam polynomial applies. **/
  struct Band {
    int number;
    double flo, fhi;
    double poly[5];  // AIPS PBCOR: 1 + c1 X + c2 X^2 + c3 X^3 + c4 X^4, X = (r' f_GHz)^2.
  };
  constexpr Band BANDS[4] = {
      {2, 120.0, 250.0, {1.0, -3.089e-3, 39.314e-7, -23.011e-10, 5.037e-13}},
      {3, 250.0, 500.0, {1.0, -3.129e-3, 38.816e-7, -21.608e-10, 4.483e-13}},
      {4, 550.0, 850.0, {1.0, -3.263e-3, 42.618e-7, -25.580e-10, 5.823e-13}},
      {5, 1000.0, 1460.0, {1.0, -2.614e-3, 27.594e-7, -13.268e-10, 2.395e-13}},
  };
}  // namespace arachne::gmrt

#endif
