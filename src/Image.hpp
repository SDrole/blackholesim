#pragma once
#include <cstdint>
#include <string>
#include <vector>

namespace bhsim {

// -----------------------------------------------------------------------------
// Floating-point RGB image buffer (linear, HDR). Writing applies the
// tone-mapping ACES filmic puis l'encodage gamma 2.2 (sRGB).
//   - PPM (P6): standard graphics format, no dependency.
//   - BMP (24 bits) : s'ouvre nativement sous Windows.
// -----------------------------------------------------------------------------
class Image {
public:
    Image() = default;
    Image(int width, int height);

    int width()  const { return width_; }
    int height() const { return height_; }

    void setPixel(int i, int j, double r, double g, double b);

    // Convolves the linear HDR image with a Gaussian point spread function
    // (PSF), with weighted mixing (haloWeight < 1 => energy conserved, not
    // added). Models the response of a real instrument (diffraction + scattering),
    // not an artistic effect: see Config::glow*.
    void applyPointSpreadFunction(double haloRadiusFrac, double haloWeight);

    bool writePPM(const std::string& path) const;
    bool writeBMP(const std::string& path) const;

private:
    // Resolves a linear HDR pixel into displayable 8-bit RGB (tone map + gamma).
    void resolve(int i, int j, uint8_t& r, uint8_t& g, uint8_t& b) const;

    int width_ = 0, height_ = 0;
    std::vector<double> data_;        // 3 * width * height, linear RGB
};

// --- Export of scientific matrices as CSV (rows j, columns i) ---
bool writeMatrixCSV(const std::string& path,
                    const std::vector<double>& data, int width, int height);
bool writeMatrixCSV(const std::string& path,
                    const std::vector<int>& data, int width, int height);

}  // namespace bhsim
