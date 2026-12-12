#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#include <commdlg.h>
#include <commctrl.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <string>
#include <vector>

#pragma comment(lib, "user32.lib")
#pragma comment(lib, "gdi32.lib")
#pragma comment(lib, "comdlg32.lib")
#pragma comment(lib, "comctl32.lib")

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

// Идентификаторы элементов управления главного окна
enum ControlId {
    IDC_QUALITY_SLIDER = 1001,
    IDC_RADIO_FFT      = 1002,
    IDC_RADIO_DCT      = 1003,
    IDC_CHK_YCBCR      = 1004,
    IDC_BTN_LOAD_BMP   = 1005,
    IDC_BTN_TEST_BMP   = 1006,
    IDC_BTN_CH_Y       = 1007,
    IDC_BTN_CH_CB      = 1008,
    IDC_BTN_CH_CR      = 1009,
    IDC_BTN_LOSS_MAP   = 1010,
    IDC_BTN_SAVE_BMP   = 1011
};

// Буфер RGB-изображения (3 байта на пиксель в порядке R, G, B, сверху вниз)
struct RgbImage {
    int width = 0;
    int height = 0;
    std::string formatLabel = "BMP 24-bit";
    size_t sourceFileBytes = 0;
    std::vector<uint8_t> rgb; // размер width * height * 3

    void resize(int w, int h) {
        width = std::max(1, w);
        height = std::max(1, h);
        rgb.assign(static_cast<size_t>(width) * height * 3, 0);
    }
};

// Результаты работы кодека
struct CodecResult {
    RgbImage restored;
    RgbImage lossMap;
    RgbImage specY;
    RgbImage specCb;
    RgbImage specCr;
    double mse = 0.0;
    double psnr = 0.0;
    double keptPercent = 0.0;
    size_t keptCoeffs = 0;
    size_t estCompressedBytes = 64;
    double compressionRatio = 1.0;
    double elapsedMs = 0.0;
};

// Математическое ядро 2D FFT 8x8 и 2D DCT-II 8x8
class FourierEngine {
public:
    FourierEngine() {
        for (int k = 0; k < 4; ++k) {
            cos8_[k] = std::cos(-2.0 * M_PI * k / 8.0);
            sin8_[k] = std::sin(-2.0 * M_PI * k / 8.0);
        }

        const double invSqrt8 = 1.0 / std::sqrt(8.0);
        const double half = 0.5;
        for (int u = 0; u < 8; ++u) {
            const double alpha = (u == 0) ? invSqrt8 : half;
            for (int x = 0; x < 8; ++x) {
                const double val = alpha * std::cos(((2.0 * x + 1.0) * u * M_PI) / 16.0);
                dctC_[u][x] = val;
                dctCT_[x][u] = val;
            }
        }
    }

    // 1D Radix-2 Cooley-Tukey FFT длины 8 на месте (in-place)
    void fft1d8(double* re, double* im, bool inverse) const {
        std::swap(re[1], re[4]);
        std::swap(im[1], im[4]);

        const double sign = inverse ? -1.0 : 1.0;
        for (int size = 2; size <= 8; size <<= 1) {
            const int halfsize = size >> 1;
            const int step = 8 / size;
            for (int i = 0; i < 8; i += size) {
                for (int k = 0; k < halfsize; ++k) {
                    const int tIdx = k * step;
                    const double c = cos8_[tIdx];
                    const double s = sign * sin8_[tIdx];
                    const int idx1 = i + k;
                    const int idx2 = idx1 + halfsize;

                    const double r2 = re[idx2];
                    const double i2 = im[idx2];
                    const double tpre = r2 * c - i2 * s;
                    const double tpim = r2 * s + i2 * c;

                    const double r1 = re[idx1];
                    const double i1 = im[idx1];
                    re[idx2] = r1 - tpre;
                    im[idx2] = i1 - tpim;
                    re[idx1] = r1 + tpre;
                    im[idx1] = i1 + tpim;
                }
            }
        }

        if (inverse) {
            for (int i = 0; i < 8; ++i) {
                re[i] /= 8.0;
                im[i] /= 8.0;
            }
        }
    }

    // 2D FFT 8x8 по строкам и столбцам
    void fft2d8x8(double* re, double* im, bool inverse) const {
        for (int y = 0; y < 8; ++y) {
            fft1d8(&re[y * 8], &im[y * 8], inverse);
        }

        double colRe[8];
        double colIm[8];
        for (int x = 0; x < 8; ++x) {
            for (int y = 0; y < 8; ++y) {
                colRe[y] = re[y * 8 + x];
                colIm[y] = im[y * 8 + x];
            }
            fft1d8(colRe, colIm, inverse);
            for (int y = 0; y < 8; ++y) {
                re[y * 8 + x] = colRe[y];
                im[y * 8 + x] = colIm[y];
            }
        }
    }

    // Прямое 2D DCT-II для блока 8x8 (64 элемента): F = C * B * C^T
    void dct2d8x8(double* block) const {
        double tmp[64];
        for (int u = 0; u < 8; ++u) {
            const int uOff = u * 8;
            for (int x = 0; x < 8; ++x) {
                double sum = 0.0;
                for (int k = 0; k < 8; ++k) {
                    sum += dctC_[u][k] * block[k * 8 + x];
                }
                tmp[uOff + x] = sum;
            }
        }

        for (int u = 0; u < 8; ++u) {
            const int uOff = u * 8;
            for (int v = 0; v < 8; ++v) {
                double sum = 0.0;
                for (int k = 0; k < 8; ++k) {
                    sum += tmp[uOff + k] * dctCT_[k][v];
                }
                block[uOff + v] = sum;
            }
        }
    }

    // Обратное 2D IDCT-II для блока 8x8 (64 элемента): B = C^T * F * C
    void idct2d8x8(double* block) const {
        double tmp[64];
        for (int y = 0; y < 8; ++y) {
            const int yOff = y * 8;
            for (int v = 0; v < 8; ++v) {
                double sum = 0.0;
                for (int k = 0; k < 8; ++k) {
                    sum += dctCT_[y][k] * block[k * 8 + v];
                }
                tmp[yOff + v] = sum;
            }
        }

        for (int y = 0; y < 8; ++y) {
            const int yOff = y * 8;
            for (int x = 0; x < 8; ++x) {
                double sum = 0.0;
                for (int k = 0; k < 8; ++k) {
                    sum += tmp[yOff + k] * dctC_[k][x];
                }
                block[yOff + x] = sum;
            }
        }
    }

private:
    double cos8_[4]{};
    double sin8_[4]{};
    double dctC_[8][8]{};
    double dctCT_[8][8]{};
};

// Работа с несжатыми BMP (чтение 8/24/32-bit, запись 24-bit и генерация тестовых кадров)
class BmpCodec {
public:
    static bool loadBmpFile(const std::wstring& path, RgbImage& outImg, std::string& errMsg) {
        try {
            std::ifstream file(path.c_str(), std::ios::binary | std::ios::ate);
            if (!file.is_open()) {
                errMsg = "Не удалось открыть файл.";
                return false;
            }

            const std::streamsize sz = file.tellg();
            if (sz < 54 || sz > 256 * 1024 * 1024) {
                errMsg = "Некорректный размер файла BMP.";
                return false;
            }

            file.seekg(0, std::ios::beg);
            std::vector<uint8_t> data(static_cast<size_t>(sz));
            if (!file.read(reinterpret_cast<char*>(data.data()), sz)) {
                errMsg = "Ошибка чтения данных BMP.";
                return false;
            }

            if (data[0] != 'B' || data[1] != 'M') {
                errMsg = "Файл не начинается с сигнатуры BM (поддерживаются несжатые BMP).";
                return false;
            }

            auto readU32 = [&](size_t off) -> uint32_t {
                uint32_t v = 0;
                std::memcpy(&v, &data[off], sizeof(uint32_t));
                return v;
            };
            auto readI32 = [&](size_t off) -> int32_t {
                int32_t v = 0;
                std::memcpy(&v, &data[off], sizeof(int32_t));
                return v;
            };
            auto readU16 = [&](size_t off) -> uint16_t {
                uint16_t v = 0;
                std::memcpy(&v, &data[off], sizeof(uint16_t));
                return v;
            };

            const uint32_t pixelOffset = readU32(10);
            const uint32_t dibSize = readU32(14);
            const int32_t width = readI32(18);
            const int32_t rawHeight = readI32(22);
            const int32_t height = std::abs(rawHeight);
            const bool topDown = (rawHeight < 0);
            const uint16_t planes = readU16(26);
            const uint16_t bpp = readU16(28);
            const uint32_t compression = readU32(30);
            const uint32_t colorsUsed = (dibSize >= 40) ? readU32(46) : 0;

            if (planes != 1 || compression != 0 || (bpp != 8 && bpp != 24 && bpp != 32) ||
                width <= 0 || height <= 0 || width > 4096 || height > 4096) {
                errMsg = "Поддерживаются только несжатые BMP 8/24/32-bit до 4096x4096.";
                return false;
            }

            std::vector<uint8_t> palette;
            if (bpp == 8) {
                const size_t numColors = (colorsUsed > 0) ? static_cast<size_t>(colorsUsed) : 256;
                const size_t palOffset = 14 + static_cast<size_t>(dibSize);
                palette.assign(numColors * 3, 0);
                for (size_t i = 0; i < numColors; ++i) {
                    const size_t pIdx = palOffset + i * 4;
                    if (pIdx + 2 < data.size()) {
                        palette[i * 3 + 0] = data[pIdx + 2]; // R
                        palette[i * 3 + 1] = data[pIdx + 1]; // G
                        palette[i * 3 + 2] = data[pIdx + 0]; // B
                    }
                }
            }

            const size_t rowSize = ((static_cast<size_t>(bpp) * width + 31) / 32) * 4;
            outImg.resize(width, height);
            outImg.sourceFileBytes = data.size();

            char fmtBuf[64];
            std::snprintf(fmtBuf, sizeof(fmtBuf), "BMP %u-bit", static_cast<unsigned>(bpp));
            outImg.formatLabel = fmtBuf;

            for (int y = 0; y < height; ++y) {
                const int srcY = topDown ? y : (height - 1 - y);
                const size_t rowStart = static_cast<size_t>(pixelOffset) + static_cast<size_t>(srcY) * rowSize;
                const size_t dstRow = static_cast<size_t>(y) * width * 3;

                for (int x = 0; x < width; ++x) {
                    const size_t dIdx = dstRow + static_cast<size_t>(x) * 3;
                    if (bpp == 24) {
                        const size_t sIdx = rowStart + static_cast<size_t>(x) * 3;
                        if (sIdx + 2 < data.size()) {
                            outImg.rgb[dIdx + 0] = data[sIdx + 2];
                            outImg.rgb[dIdx + 1] = data[sIdx + 1];
                            outImg.rgb[dIdx + 2] = data[sIdx + 0];
                        }
                    } else if (bpp == 32) {
                        const size_t sIdx = rowStart + static_cast<size_t>(x) * 4;
                        if (sIdx + 2 < data.size()) {
                            outImg.rgb[dIdx + 0] = data[sIdx + 2];
                            outImg.rgb[dIdx + 1] = data[sIdx + 1];
                            outImg.rgb[dIdx + 2] = data[sIdx + 0];
                        }
                    } else if (bpp == 8) {
                        const size_t sIdx = rowStart + static_cast<size_t>(x);
                        if (sIdx < data.size()) {
                            const size_t pIdx = static_cast<size_t>(data[sIdx]) * 3;
                            outImg.rgb[dIdx + 0] = palette[pIdx + 0];
                            outImg.rgb[dIdx + 1] = palette[pIdx + 1];
                            outImg.rgb[dIdx + 2] = palette[pIdx + 2];
                        }
                    }
                }
            }

            return true;
        } catch (...) {
            errMsg = "Непредвиденная ошибка при разборе BMP.";
            return false;
        }
    }

    static bool saveBmp24File(const std::wstring& path, const RgbImage& img, std::string& errMsg) {
        try {
            if (img.width <= 0 || img.height <= 0 || img.rgb.size() < static_cast<size_t>(img.width) * img.height * 3) {
                errMsg = "Пустое изображение для сохранения.";
                return false;
            }

            const uint32_t w = static_cast<uint32_t>(img.width);
            const uint32_t h = static_cast<uint32_t>(img.height);
            const uint32_t rowSize = ((24u * w + 31u) / 32u) * 4u;
            const uint32_t pixelArraySize = rowSize * h;
            const uint32_t fileSize = 54u + pixelArraySize;

            std::vector<uint8_t> out(fileSize, 0);
            out[0] = 'B';
            out[1] = 'M';

            auto writeU32 = [&](size_t off, uint32_t val) {
                std::memcpy(&out[off], &val, sizeof(uint32_t));
            };
            auto writeI32 = [&](size_t off, int32_t val) {
                std::memcpy(&out[off], &val, sizeof(int32_t));
            };
            auto writeU16 = [&](size_t off, uint16_t val) {
                std::memcpy(&out[off], &val, sizeof(uint16_t));
            };

            writeU32(2, fileSize);
            writeU32(6, 0);
            writeU32(10, 54);

            writeU32(14, 40);
            writeI32(18, static_cast<int32_t>(w));
            writeI32(22, static_cast<int32_t>(h));
            writeU16(26, 1);
            writeU16(28, 24);
            writeU32(30, 0);
            writeU32(34, pixelArraySize);
            writeI32(38, 2835);
            writeI32(42, 2835);
            writeU32(46, 0);
            writeU32(50, 0);

            for (uint32_t y = 0; y < h; ++y) {
                const size_t srcRow = static_cast<size_t>(h - 1u - y) * w * 3;
                const size_t dstRow = 54u + static_cast<size_t>(y) * rowSize;
                for (uint32_t x = 0; x < w; ++x) {
                    const size_t sIdx = srcRow + static_cast<size_t>(x) * 3;
                    const size_t dIdx = dstRow + static_cast<size_t>(x) * 3;
                    out[dIdx + 0] = img.rgb[sIdx + 2]; // B
                    out[dIdx + 1] = img.rgb[sIdx + 1]; // G
                    out[dIdx + 2] = img.rgb[sIdx + 0]; // R
                }
            }

            std::ofstream file(path.c_str(), std::ios::binary);
            if (!file.is_open()) {
                errMsg = "Не удалось создать файл на диске.";
                return false;
            }
            file.write(reinterpret_cast<const char*>(out.data()), static_cast<std::streamsize>(out.size()));
            if (!file.good()) {
                errMsg = "Ошибка записи байтов BMP.";
                return false;
            }
            return true;
        } catch (...) {
            errMsg = "Непредвиденная ошибка при сохранении BMP.";
            return false;
        }
    }

    static RgbImage createSample(int variant) {
        const bool nonMult = (variant % 2 == 1);
        const int w = nonMult ? 317 : 256;
        const int h = nonMult ? 213 : 256;

        RgbImage img;
        img.resize(w, h);
        img.formatLabel = "BMP 24-bit (Тест)";
        const size_t rowSize = ((24u * static_cast<size_t>(w) + 31u) / 32u) * 4u;
        img.sourceFileBytes = 54u + rowSize * static_cast<size_t>(h);

        for (int y = 0; y < h; ++y) {
            const double ny = static_cast<double>(y) / std::max(1, h - 1);
            for (int x = 0; x < w; ++x) {
                const double nx = static_cast<double>(x) / std::max(1, w - 1);
                double r = 0.0, g = 0.0, b = 0.0;

                if (!nonMult) {
                    r = (1.0 - nx) * 35.0 + nx * ny * 225.0;
                    g = (1.0 - ny) * 140.0 + 90.0 * std::sin(nx * M_PI);
                    b = 210.0 * (1.0 - ny * 0.5) + 40.0 * std::cos(nx * 6.0);

                    if (x >= 24 && x < 100 && y >= 28 && y < 104) {
                        if (x >= 38 && x < 86 && y >= 42 && y < 90) {
                            r = 12.0; g = 18.0; b = 34.0;
                        } else {
                            r = 248.0; g = 250.0; b = 252.0;
                        }
                    }

                    if (x >= 24 && x < 88 && y >= 125 && y < 169) {
                        if (((x - 24) / 2) % 2 == 0) {
                            r = 255.0; g = 255.0; b = 255.0;
                        } else {
                            r = 15.0; g = 23.0; b = 42.0;
                        }
                    }

                    const double dx = static_cast<double>(x) - 185.0;
                    const double dy = static_cast<double>(y) - 70.0;
                    const double dist2 = dx * dx + dy * dy;
                    if (dist2 < 45.0 * 45.0) {
                        const double factor = std::max(0.0, 1.0 - std::sqrt(dist2) / 45.0);
                        r = r * (1.0 - factor) + 254.0 * factor;
                        g = g * (1.0 - factor) + 240.0 * factor;
                        b = b * (1.0 - factor) + 138.0 * factor;
                    }
                } else {
                    const double dx = static_cast<double>(x) - w * 0.5;
                    const double dy = static_cast<double>(y) - h * 0.5;
                    const double wave = 0.5 + 0.5 * std::cos((dx * dx + dy * dy) * 0.012);
                    r = wave * (128.0 + 127.0 * std::sin(x * 0.025));
                    g = wave * (128.0 + 127.0 * std::cos(y * 0.025));
                    b = (1.0 - wave * 0.5) * 220.0;
                }

                const size_t idx = (static_cast<size_t>(y) * w + static_cast<size_t>(x)) * 3;
                img.rgb[idx + 0] = static_cast<uint8_t>(std::clamp(r, 0.0, 255.0));
                img.rgb[idx + 1] = static_cast<uint8_t>(std::clamp(g, 0.0, 255.0));
                img.rgb[idx + 2] = static_cast<uint8_t>(std::clamp(b, 0.0, 255.0));
            }
        }
        return img;
    }
};

// Псевдоцветная визуализация магнитуды спектра
inline void colorizeMagnitude(double magnitude, double scaleRef, uint8_t& outR, uint8_t& outG, uint8_t& outB) {
    if (magnitude <= 1e-6) {
        outR = 8;
        outG = 12;
        outB = 24;
        return;
    }
    const double norm = std::min(1.0, std::log1p(magnitude) / std::log1p(scaleRef));
    double r = 0.0, g = 0.0, b = 0.0;
    if (norm < 0.35) {
        const double t = norm / 0.35;
        r = 30.0 + t * 110.0;
        g = 15.0 + t * 25.0;
        b = 70.0 + t * 140.0;
    } else if (norm < 0.75) {
        const double t = (norm - 0.35) / 0.40;
        r = 140.0 + t * 115.0;
        g = 40.0 + t * 145.0;
        b = 210.0 - t * 160.0;
    } else {
        const double t = (norm - 0.75) / 0.25;
        r = 255.0;
        g = 185.0 + t * 70.0;
        b = 50.0 + t * 205.0;
    }
    outR = static_cast<uint8_t>(std::clamp(r, 0.0, 255.0));
    outG = static_cast<uint8_t>(std::clamp(g, 0.0, 255.0));
    outB = static_cast<uint8_t>(std::clamp(b, 0.0, 255.0));
}

// Выполнение полного пайплайна сжатия и восстановления (2D FFT 8x8 или 2D DCT 8x8)
class CodecPipeline {
public:
    explicit CodecPipeline(const FourierEngine& engine) : engine_(engine) {}

    CodecResult run(const RgbImage& src, int quality, bool useDct, bool chromaSub) const {
        LARGE_INTEGER freq{}, tStart{}, tEnd{};
        QueryPerformanceFrequency(&freq);
        QueryPerformanceCounter(&tStart);

        CodecResult res;
        const int w = src.width;
        const int h = src.height;
        const size_t nPix = static_cast<size_t>(w) * h;

        std::vector<double> chY(nPix, 0.0);
        std::vector<double> chCb(nPix, 0.0);
        std::vector<double> chCr(nPix, 0.0);

        for (size_t i = 0; i < nPix; ++i) {
            const double r = src.rgb[i * 3 + 0];
            const double g = src.rgb[i * 3 + 1];
            const double b = src.rgb[i * 3 + 2];
            chY[i]  =  0.299 * r + 0.587 * g + 0.114 * b - 128.0;
            chCb[i] = -0.168736 * r - 0.331264 * g + 0.5 * b;
            chCr[i] =  0.5 * r - 0.418688 * g - 0.081312 * b;
        }

        const int qClamped = std::clamp(quality, 1, 100);
        const double qNorm = static_cast<double>(qClamped) / 100.0;
        const double lumaKeep = std::pow(qNorm, 1.35);
        const double chromaKeep = chromaSub ? (std::pow(qNorm, 1.85) * 0.65) : lumaKeep;

        const double lumaStep = (qClamped == 100) ? 0.0 : (std::pow(1.0 - qNorm, 2.2) * 180.0);
        const double chromaStep = (qClamped == 100)
            ? 0.0
            : (std::pow(1.0 - qNorm, 2.0) * (chromaSub ? 320.0 : 180.0));

        std::vector<double> outY(nPix, 0.0), outCb(nPix, 0.0), outCr(nPix, 0.0);
        size_t totY = 0, keptY = 0;
        size_t totCb = 0, keptCb = 0;
        size_t totCr = 0, keptCr = 0;

        processChannel(chY, outY, res.specY, w, h, useDct, lumaKeep, lumaStep, totY, keptY);
        processChannel(chCb, outCb, res.specCb, w, h, useDct, chromaKeep, chromaStep, totCb, keptCb);
        processChannel(chCr, outCr, res.specCr, w, h, useDct, chromaKeep, chromaStep, totCr, keptCr);

        res.restored.resize(w, h);
        res.lossMap.resize(w, h);

        double sqErr = 0.0;
        for (size_t i = 0; i < nPix; ++i) {
            const double yv = outY[i] + 128.0;
            const double cbv = outCb[i];
            const double crv = outCr[i];

            const int r = static_cast<int>(std::clamp(std::round(yv + 1.402 * crv), 0.0, 255.0));
            const int g = static_cast<int>(std::clamp(std::round(yv - 0.344136 * cbv - 0.714136 * crv), 0.0, 255.0));
            const int b = static_cast<int>(std::clamp(std::round(yv + 1.772 * cbv), 0.0, 255.0));

            res.restored.rgb[i * 3 + 0] = static_cast<uint8_t>(r);
            res.restored.rgb[i * 3 + 1] = static_cast<uint8_t>(g);
            res.restored.rgb[i * 3 + 2] = static_cast<uint8_t>(b);

            const int dr = r - static_cast<int>(src.rgb[i * 3 + 0]);
            const int dg = g - static_cast<int>(src.rgb[i * 3 + 1]);
            const int db = b - static_cast<int>(src.rgb[i * 3 + 2]);
            sqErr += static_cast<double>(dr * dr + dg * dg + db * db);

            res.lossMap.rgb[i * 3 + 0] = static_cast<uint8_t>(std::min(255, std::abs(dr) * 5));
            res.lossMap.rgb[i * 3 + 1] = static_cast<uint8_t>(std::min(255, std::abs(dg) * 5));
            res.lossMap.rgb[i * 3 + 2] = static_cast<uint8_t>(std::min(255, std::abs(db) * 5));
        }

        res.mse = sqErr / static_cast<double>(nPix * 3);
        res.psnr = (res.mse <= 1e-12) ? 999.0 : (10.0 * std::log10((255.0 * 255.0) / res.mse));

        const size_t totalCoeffs = totY + totCb + totCr;
        res.keptCoeffs = keptY + keptCb + keptCr;
        res.keptPercent = (totalCoeffs > 0) ? (static_cast<double>(res.keptCoeffs) * 100.0 / totalCoeffs) : 0.0;

        const double bytesPerCoeff = useDct ? 0.85 : 1.55;
        res.estCompressedBytes = std::max<size_t>(64, static_cast<size_t>(std::round(res.keptCoeffs * bytesPerCoeff + 64.0)));
        res.compressionRatio = (res.estCompressedBytes > 0)
            ? (static_cast<double>(src.sourceFileBytes) / static_cast<double>(res.estCompressedBytes))
            : 1.0;

        QueryPerformanceCounter(&tEnd);
        res.elapsedMs = static_cast<double>(tEnd.QuadPart - tStart.QuadPart) * 1000.0 / static_cast<double>(freq.QuadPart);
        return res;
    }

private:
    const FourierEngine& engine_;

    void processChannel(
        const std::vector<double>& srcCh,
        std::vector<double>& dstCh,
        RgbImage& specOut,
        int width,
        int height,
        bool useDct,
        double keepRatio,
        double quantStep,
        size_t& outTotal,
        size_t& outKept) const {
        specOut.resize(width, height);
        outTotal = 0;
        outKept = 0;

        const int blocksX = (width + 7) / 8;
        const int blocksY = (height + 7) / 8;

        if (!useDct) {
            const double maxDist = std::sqrt(32.0);
            const double cutoffDist = (keepRatio >= 0.999) ? 10.0 : std::max(0.5, keepRatio * maxDist);

            for (int by = 0; by < blocksY; ++by) {
                const int baseY = by * 8;
                for (int bx = 0; bx < blocksX; ++bx) {
                    const int baseX = bx * 8;
                    double re[64]{};
                    double im[64]{};

                    for (int y = 0; y < 8; ++y) {
                        const int sy = std::min(height - 1, baseY + y);
                        for (int x = 0; x < 8; ++x) {
                            const int sx = std::min(width - 1, baseX + x);
                            re[y * 8 + x] = srcCh[static_cast<size_t>(sy) * width + sx];
                            im[y * 8 + x] = 0.0;
                        }
                    }

                    engine_.fft2d8x8(re, im, false);

                    for (int u = 0; u < 8; ++u) {
                        const int su = (u + 4) & 7;
                        const double du = static_cast<double>(su - 4);
                        const int py = baseY + su;
                        for (int v = 0; v < 8; ++v) {
                            const int sv = (v + 4) & 7;
                            const double dv = static_cast<double>(sv - 4);
                            const int idx = u * 8 + v;
                            const double dist = std::sqrt(du * du + dv * dv);

                            ++outTotal;
                            double rVal = re[idx];
                            double iVal = im[idx];

                            if (u == 0 && v == 0) {
                                ++outKept;
                            } else if (dist > cutoffDist) {
                                rVal = 0.0;
                                iVal = 0.0;
                            } else if (quantStep > 0.0) {
                                const double freqWeight = 1.0 + (dist / maxDist) * 2.5;
                                const double step = quantStep * freqWeight;
                                rVal = std::round(rVal / step) * step;
                                iVal = std::round(iVal / step) * step;
                                if (rVal != 0.0 || iVal != 0.0) {
                                    ++outKept;
                                }
                            } else {
                                if (rVal != 0.0 || iVal != 0.0) {
                                    ++outKept;
                                }
                            }

                            re[idx] = rVal;
                            im[idx] = iVal;

                            const int px = baseX + sv;
                            if (px < width && py < height) {
                                const double mag = std::hypot(rVal, iVal);
                                uint8_t sr = 0, sg = 0, sb = 0;
                                colorizeMagnitude(mag, 3500.0, sr, sg, sb);
                                const size_t pIdx = (static_cast<size_t>(py) * width + px) * 3;
                                specOut.rgb[pIdx + 0] = sr;
                                specOut.rgb[pIdx + 1] = sg;
                                specOut.rgb[pIdx + 2] = sb;
                            }
                        }
                    }

                    engine_.fft2d8x8(re, im, true);

                    for (int y = 0; y < 8; ++y) {
                        const int sy = baseY + y;
                        if (sy >= height) break;
                        for (int x = 0; x < 8; ++x) {
                            const int sx = baseX + x;
                            if (sx >= width) break;
                            dstCh[static_cast<size_t>(sy) * width + sx] = re[y * 8 + x];
                        }
                    }
                }
            }
        } else {
            const double maxDist = std::sqrt(98.0);
            const double cutoffDist = (keepRatio >= 0.999) ? 15.0 : std::max(0.8, keepRatio * maxDist);

            for (int by = 0; by < blocksY; ++by) {
                const int baseY = by * 8;
                for (int bx = 0; bx < blocksX; ++bx) {
                    const int baseX = bx * 8;
                    double block[64]{};

                    for (int y = 0; y < 8; ++y) {
                        const int sy = std::min(height - 1, baseY + y);
                        for (int x = 0; x < 8; ++x) {
                            const int sx = std::min(width - 1, baseX + x);
                            block[y * 8 + x] = srcCh[static_cast<size_t>(sy) * width + sx];
                        }
                    }

                    engine_.dct2d8x8(block);

                    for (int u = 0; u < 8; ++u) {
                        const int py = baseY + u;
                        for (int v = 0; v < 8; ++v) {
                            const int idx = u * 8 + v;
                            const double dist = std::sqrt(static_cast<double>(u * u + v * v));

                            ++outTotal;
                            double val = block[idx];

                            if (u == 0 && v == 0) {
                                ++outKept;
                            } else if (dist > cutoffDist) {
                                val = 0.0;
                            } else if (quantStep > 0.0) {
                                const double freqWeight = 1.0 + (dist / maxDist) * 2.5;
                                const double step = (quantStep / 8.0) * freqWeight;
                                val = std::round(val / step) * step;
                                if (val != 0.0) {
                                    ++outKept;
                                }
                            } else {
                                if (val != 0.0) {
                                    ++outKept;
                                }
                            }

                            block[idx] = val;

                            const int px = baseX + v;
                            if (px < width && py < height) {
                                uint8_t sr = 0, sg = 0, sb = 0;
                                colorizeMagnitude(std::abs(val), 850.0, sr, sg, sb);
                                const size_t pIdx = (static_cast<size_t>(py) * width + px) * 3;
                                specOut.rgb[pIdx + 0] = sr;
                                specOut.rgb[pIdx + 1] = sg;
                                specOut.rgb[pIdx + 2] = sb;
                            }
                        }
                    }

                    engine_.idct2d8x8(block);

                    for (int y = 0; y < 8; ++y) {
                        const int sy = baseY + y;
                        if (sy >= height) break;
                        for (int x = 0; x < 8; ++x) {
                            const int sx = baseX + x;
                            if (sx >= width) break;
                            dstCh[static_cast<size_t>(sy) * width + sx] = block[y * 8 + x];
                        }
                    }
                }
            }
        }
    }
};

// Состояние Win32 GUI приложения
struct AppState {
    HWND hwnd = nullptr;
    HWND hSlider = nullptr;
    HWND hRadioFft = nullptr;
    HWND hRadioDct = nullptr;
    HWND hChkYcbcr = nullptr;
    HWND hBtnLoadBmp = nullptr;
    HWND hBtnTestBmp = nullptr;
    HWND hBtnChY = nullptr;
    HWND hBtnChCb = nullptr;
    HWND hBtnChCr = nullptr;
    HWND hBtnLossMap = nullptr;
    HWND hBtnSaveBmp = nullptr;

    FourierEngine engine;
    CodecPipeline pipeline{engine};

    RgbImage source;
    CodecResult result;

    int quality = 35;
    bool useDct = false;
    bool chromaSub = true;
    char activeChannel = 'Y';
    bool showLossMap = false;
    int sampleVariant = 0;

    RECT paneRects[3]{};

    void recompute() {
        result = pipeline.run(source, quality, useDct, chromaSub);
        if (hwnd) {
            InvalidateRect(hwnd, nullptr, FALSE);
        }
    }
};

// Отрисовка RgbImage в заданный прямоугольник через DIB + StretchDIBits
void drawRgbImageInRect(HDC hdc, const RgbImage& img, const RECT& rect) {
    HBRUSH bgBrush = CreateSolidBrush(RGB(11, 17, 32));
    FillRect(hdc, &rect, bgBrush);
    DeleteObject(bgBrush);

    if (img.width <= 0 || img.height <= 0 || img.rgb.empty()) {
        return;
    }

    const int boxW = std::max(1, static_cast<int>(rect.right - rect.left));
    const int boxH = std::max(1, static_cast<int>(rect.bottom - rect.top));

    const double scaleX = static_cast<double>(boxW) / img.width;
    const double scaleY = static_cast<double>(boxH) / img.height;
    const double scale = std::min({scaleX, scaleY, 1.0});

    const int dstW = std::max(1, static_cast<int>(img.width * scale));
    const int dstH = std::max(1, static_cast<int>(img.height * scale));
    const int dstX = rect.left + (boxW - dstW) / 2;
    const int dstY = rect.top + (boxH - dstH) / 2;

    const int dibRowSize = ((24 * img.width + 31) / 32) * 4;
    std::vector<uint8_t> dibPixels(static_cast<size_t>(dibRowSize) * img.height, 0);

    for (int y = 0; y < img.height; ++y) {
        const size_t srcRow = static_cast<size_t>(img.height - 1 - y) * img.width * 3;
        const size_t dstRow = static_cast<size_t>(y) * dibRowSize;
        for (int x = 0; x < img.width; ++x) {
            const size_t sIdx = srcRow + static_cast<size_t>(x) * 3;
            const size_t dIdx = dstRow + static_cast<size_t>(x) * 3;
            dibPixels[dIdx + 0] = img.rgb[sIdx + 2]; // B
            dibPixels[dIdx + 1] = img.rgb[sIdx + 1]; // G
            dibPixels[dIdx + 2] = img.rgb[sIdx + 0]; // R
        }
    }

    BITMAPINFO bmi{};
    bmi.bmiHeader.biSize = sizeof(BITMAPINFOHEADER);
    bmi.bmiHeader.biWidth = img.width;
    bmi.bmiHeader.biHeight = img.height;
    bmi.bmiHeader.biPlanes = 1;
    bmi.bmiHeader.biBitCount = 24;
    bmi.bmiHeader.biCompression = BI_RGB;

    const int prevMode = SetStretchBltMode(hdc, HALFTONE);
    StretchDIBits(
        hdc,
        dstX, dstY, dstW, dstH,
        0, 0, img.width, img.height,
        dibPixels.data(),
        &bmi,
        DIB_RGB_COLORS,
        SRCCOPY);
    SetStretchBltMode(hdc, prevMode);
}

void layoutControls(AppState* app, int clientW, int clientH) {
    const int margin = 10;
    const int topH = 44;

    MoveWindow(app->hBtnLoadBmp, margin, 10, 125, 26, TRUE);
    MoveWindow(app->hBtnTestBmp, margin + 132, 10, 95, 26, TRUE);

    MoveWindow(app->hSlider, margin + 240, 11, 165, 24, TRUE);

    MoveWindow(app->hRadioFft, margin + 418, 10, 72, 26, TRUE);
    MoveWindow(app->hRadioDct, margin + 494, 10, 72, 26, TRUE);
    MoveWindow(app->hChkYcbcr, margin + 574, 10, 115, 26, TRUE);

    const int rightGroupX = std::max(margin + 700, clientW - margin - 265);
    MoveWindow(app->hBtnChY, rightGroupX, 10, 30, 26, TRUE);
    MoveWindow(app->hBtnChCb, rightGroupX + 33, 10, 34, 26, TRUE);
    MoveWindow(app->hBtnChCr, rightGroupX + 70, 10, 34, 26, TRUE);
    MoveWindow(app->hBtnLossMap, rightGroupX + 110, 10, 82, 26, TRUE);
    MoveWindow(app->hBtnSaveBmp, rightGroupX + 196, 10, 69, 26, TRUE);

    const int gridTop = margin + topH;
    const int gridH = std::max(180, clientH - gridTop - margin);
    const int gap = 10;
    const int colW = std::max(150, (clientW - margin * 2 - gap * 2) / 3);

    for (int i = 0; i < 3; ++i) {
        const int left = margin + i * (colW + gap);
        app->paneRects[i].left = left + 8;
        app->paneRects[i].top = gridTop + 34;
        app->paneRects[i].right = left + colW - 8;
        app->paneRects[i].bottom = gridTop + gridH - 34;
    }
}

void paintWindow(AppState* app, HWND hwnd) {
    PAINTSTRUCT ps{};
    HDC hdc = BeginPaint(hwnd, &ps);

    RECT clientRect{};
    GetClientRect(hwnd, &clientRect);
    const int cw = clientRect.right - clientRect.left;
    const int ch = clientRect.bottom - clientRect.top;

    HDC memDc = CreateCompatibleDC(hdc);
    HBITMAP memBmp = CreateCompatibleBitmap(hdc, std::max(1, cw), std::max(1, ch));
    HGDIOBJ oldBmp = SelectObject(memDc, memBmp);

    HBRUSH bgBrush = CreateSolidBrush(RGB(9, 13, 22));
    FillRect(memDc, &clientRect, bgBrush);
    DeleteObject(bgBrush);

    SetBkMode(memDc, TRANSPARENT);
    HFONT hFont = static_cast<HFONT>(GetStockObject(DEFAULT_GUI_FONT));
    HGDIOBJ oldFont = SelectObject(memDc, hFont);

    // Подпись текущего значения качества рядом со слайдером
    char qBuf[32];
    std::snprintf(qBuf, sizeof(qBuf), "Q: %d%%", app->quality);
    SetTextColor(memDc, RGB(56, 189, 248));
    RECT qLabelRect{250, 14, 415, 36};
    DrawTextA(memDc, qBuf, -1, &qLabelRect, DT_RIGHT | DT_VCENTER | DT_SINGLELINE);

    const int margin = 10;
    const int topH = 44;
    const int gridTop = margin + topH;
    const int gridH = std::max(180, ch - gridTop - margin);
    const int gap = 10;
    const int colW = std::max(150, (cw - margin * 2 - gap * 2) / 3);

    HBRUSH cardBrush = CreateSolidBrush(RGB(15, 23, 42));
    HPEN borderPen = CreatePen(PS_SOLID, 1, RGB(30, 41, 59));
    HGDIOBJ oldPen = SelectObject(memDc, borderPen);

    const RgbImage* activeSpec = &app->result.specY;
    if (app->activeChannel == 'B') {
        activeSpec = &app->result.specCb;
    } else if (app->activeChannel == 'R') {
        activeSpec = &app->result.specCr;
    }

    const RgbImage* activeRecon = app->showLossMap ? &app->result.lossMap : &app->result.restored;

    for (int i = 0; i < 3; ++i) {
        const int left = margin + i * (colW + gap);
        RECT cardRect{left, gridTop, left + colW, gridTop + gridH};
        HGDIOBJ oldBrush = SelectObject(memDc, cardBrush);
        Rectangle(memDc, cardRect.left, cardRect.top, cardRect.right, cardRect.bottom);
        SelectObject(memDc, oldBrush);

        RECT titleRect{left + 10, gridTop + 6, left + colW - 10, gridTop + 28};
        SetTextColor(memDc, RGB(248, 250, 252));

        char titleBuf[128];
        if (i == 0) {
            std::snprintf(titleBuf, sizeof(titleBuf), "1. Оригинал (%s)", app->source.formatLabel.c_str());
            DrawTextA(memDc, titleBuf, -1, &titleRect, DT_LEFT | DT_VCENTER | DT_SINGLELINE);
            drawRgbImageInRect(memDc, app->source, app->paneRects[0]);

            char statBuf[128];
            std::snprintf(
                statBuf,
                sizeof(statBuf),
                "%dx%d px  |  %.1f КБ",
                app->source.width,
                app->source.height,
                static_cast<double>(app->source.sourceFileBytes) / 1024.0);
            RECT statRect{left + 10, gridTop + gridH - 26, left + colW - 10, gridTop + gridH - 6};
            SetTextColor(memDc, RGB(52, 211, 153));
            DrawTextA(memDc, statBuf, -1, &statRect, DT_LEFT | DT_VCENTER | DT_SINGLELINE);
        } else if (i == 1) {
            std::snprintf(
                titleBuf,
                sizeof(titleBuf),
                "2. Спектр %s (%s)",
                app->activeChannel == 'Y' ? "Y" : (app->activeChannel == 'B' ? "Cb" : "Cr"),
                app->useDct ? "2D DCT" : "2D FFT");
            DrawTextA(memDc, titleBuf, -1, &titleRect, DT_LEFT | DT_VCENTER | DT_SINGLELINE);
            drawRgbImageInRect(memDc, *activeSpec, app->paneRects[1]);

            char statBuf[160];
            std::snprintf(
                statBuf,
                sizeof(statBuf),
                "Частот: %.1f%%  |  Сжатие: %.1fx (~%.1f КБ)",
                app->result.keptPercent,
                app->result.compressionRatio,
                static_cast<double>(app->result.estCompressedBytes) / 1024.0);
            RECT statRect{left + 10, gridTop + gridH - 26, left + colW - 10, gridTop + gridH - 6};
            SetTextColor(memDc, RGB(192, 132, 252));
            DrawTextA(memDc, statBuf, -1, &statRect, DT_LEFT | DT_VCENTER | DT_SINGLELINE);
        } else {
            std::snprintf(
                titleBuf,
                sizeof(titleBuf),
                app->showLossMap
                    ? "3. Карта потерь x5 (%s)"
                    : "3. Восстановленное (%s)",
                app->useDct ? "2D IDCT" : "2D IFFT");
            DrawTextA(memDc, titleBuf, -1, &titleRect, DT_LEFT | DT_VCENTER | DT_SINGLELINE);
            drawRgbImageInRect(memDc, *activeRecon, app->paneRects[2]);

            char statBuf[160];
            if (app->result.psnr > 200.0) {
                std::snprintf(
                    statBuf,
                    sizeof(statBuf),
                    "PSNR: inf dB  |  MSE: %.2f  |  %.1f мс",
                    app->result.mse,
                    app->result.elapsedMs);
            } else {
                std::snprintf(
                    statBuf,
                    sizeof(statBuf),
                    "PSNR: %.2f dB  |  MSE: %.2f  |  %.1f мс",
                    app->result.psnr,
                    app->result.mse,
                    app->result.elapsedMs);
            }
            RECT statRect{left + 10, gridTop + gridH - 26, left + colW - 10, gridTop + gridH - 6};
            SetTextColor(memDc, RGB(56, 189, 248));
            DrawTextA(memDc, statBuf, -1, &statRect, DT_LEFT | DT_VCENTER | DT_SINGLELINE);
        }
    }

    SelectObject(memDc, oldPen);
    DeleteObject(borderPen);
    DeleteObject(cardBrush);
    SelectObject(memDc, oldFont);

    BitBlt(hdc, 0, 0, cw, ch, memDc, 0, 0, SRCCOPY);

    SelectObject(memDc, oldBmp);
    DeleteObject(memBmp);
    DeleteDC(memDc);

    EndPaint(hwnd, &ps);
}

LRESULT CALLBACK WndProc(HWND hwnd, UINT msg, WPARAM wParam, LPARAM lParam) {
    AppState* app = reinterpret_cast<AppState*>(GetWindowLongPtr(hwnd, GWLP_USERDATA));

    switch (msg) {
    case WM_CREATE: {
        CREATESTRUCT* cs = reinterpret_cast<CREATESTRUCT*>(lParam);
        app = reinterpret_cast<AppState*>(cs->lpCreateParams);
        SetWindowLongPtr(hwnd, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(app));
        app->hwnd = hwnd;

        HINSTANCE hInst = cs->hInstance;

        app->hBtnLoadBmp = CreateWindowExA(
            0, "BUTTON", "Загрузить BMP",
            WS_CHILD | WS_VISIBLE | BS_PUSHBUTTON,
            0, 0, 100, 24, hwnd, reinterpret_cast<HMENU>(IDC_BTN_LOAD_BMP), hInst, nullptr);

        app->hBtnTestBmp = CreateWindowExA(
            0, "BUTTON", "Тест BMP",
            WS_CHILD | WS_VISIBLE | BS_PUSHBUTTON,
            0, 0, 100, 24, hwnd, reinterpret_cast<HMENU>(IDC_BTN_TEST_BMP), hInst, nullptr);

        app->hSlider = CreateWindowExA(
            0, TRACKBAR_CLASSA, "",
            WS_CHILD | WS_VISIBLE | TBS_HORZ | TBS_NOTICKS,
            0, 0, 150, 24, hwnd, reinterpret_cast<HMENU>(IDC_QUALITY_SLIDER), hInst, nullptr);
        SendMessageA(app->hSlider, TBM_SETRANGE, TRUE, MAKELONG(1, 100));
        SendMessageA(app->hSlider, TBM_SETPOS, TRUE, app->quality);

        app->hRadioFft = CreateWindowExA(
            0, "BUTTON", "FFT 8x8",
            WS_CHILD | WS_VISIBLE | BS_AUTORADIOBUTTON | WS_GROUP,
            0, 0, 70, 24, hwnd, reinterpret_cast<HMENU>(IDC_RADIO_FFT), hInst, nullptr);

        app->hRadioDct = CreateWindowExA(
            0, "BUTTON", "DCT 8x8",
            WS_CHILD | WS_VISIBLE | BS_AUTORADIOBUTTON,
            0, 0, 70, 24, hwnd, reinterpret_cast<HMENU>(IDC_RADIO_DCT), hInst, nullptr);

        SendMessageA(app->hRadioFft, BM_SETCHECK, BST_CHECKED, 0);

        app->hChkYcbcr = CreateWindowExA(
            0, "BUTTON", "YCbCr сжатие",
            WS_CHILD | WS_VISIBLE | BS_AUTOCHECKBOX,
            0, 0, 110, 24, hwnd, reinterpret_cast<HMENU>(IDC_CHK_YCBCR), hInst, nullptr);
        SendMessageA(app->hChkYcbcr, BM_SETCHECK, BST_CHECKED, 0);

        app->hBtnChY = CreateWindowExA(
            0, "BUTTON", "Y",
            WS_CHILD | WS_VISIBLE | BS_PUSHBUTTON,
            0, 0, 30, 24, hwnd, reinterpret_cast<HMENU>(IDC_BTN_CH_Y), hInst, nullptr);

        app->hBtnChCb = CreateWindowExA(
            0, "BUTTON", "Cb",
            WS_CHILD | WS_VISIBLE | BS_PUSHBUTTON,
            0, 0, 34, 24, hwnd, reinterpret_cast<HMENU>(IDC_BTN_CH_CB), hInst, nullptr);

        app->hBtnChCr = CreateWindowExA(
            0, "BUTTON", "Cr",
            WS_CHILD | WS_VISIBLE | BS_PUSHBUTTON,
            0, 0, 34, 24, hwnd, reinterpret_cast<HMENU>(IDC_BTN_CH_CR), hInst, nullptr);

        app->hBtnLossMap = CreateWindowExA(
            0, "BUTTON", "Потери x5",
            WS_CHILD | WS_VISIBLE | BS_PUSHBUTTON,
            0, 0, 80, 24, hwnd, reinterpret_cast<HMENU>(IDC_BTN_LOSS_MAP), hInst, nullptr);

        app->hBtnSaveBmp = CreateWindowExA(
            0, "BUTTON", "Сохр. BMP",
            WS_CHILD | WS_VISIBLE | BS_PUSHBUTTON,
            0, 0, 70, 24, hwnd, reinterpret_cast<HMENU>(IDC_BTN_SAVE_BMP), hInst, nullptr);

        RECT rc{};
        GetClientRect(hwnd, &rc);
        layoutControls(app, rc.right - rc.left, rc.bottom - rc.top);

        app->source = BmpCodec::createSample(app->sampleVariant++);
        app->recompute();
        return 0;
    }

    case WM_SIZE: {
        if (app) {
            layoutControls(app, LOWORD(lParam), HIWORD(lParam));
            InvalidateRect(hwnd, nullptr, FALSE);
        }
        return 0;
    }

    case WM_HSCROLL: {
        if (app && reinterpret_cast<HWND>(lParam) == app->hSlider) {
            const int pos = static_cast<int>(SendMessageA(app->hSlider, TBM_GETPOS, 0, 0));
            app->quality = std::clamp(pos, 1, 100);
            app->recompute();
        }
        return 0;
    }

    case WM_COMMAND: {
        if (!app) break;
        const int id = LOWORD(wParam);
        const int code = HIWORD(wParam);

        if (id == IDC_RADIO_FFT && code == BN_CLICKED) {
            app->useDct = false;
            app->recompute();
        } else if (id == IDC_RADIO_DCT && code == BN_CLICKED) {
            app->useDct = true;
            app->recompute();
        } else if (id == IDC_CHK_YCBCR && code == BN_CLICKED) {
            app->chromaSub = (SendMessageA(app->hChkYcbcr, BM_GETCHECK, 0, 0) == BST_CHECKED);
            app->recompute();
        } else if (id == IDC_BTN_CH_Y && code == BN_CLICKED) {
            app->activeChannel = 'Y';
            InvalidateRect(hwnd, nullptr, FALSE);
        } else if (id == IDC_BTN_CH_CB && code == BN_CLICKED) {
            app->activeChannel = 'B';
            InvalidateRect(hwnd, nullptr, FALSE);
        } else if (id == IDC_BTN_CH_CR && code == BN_CLICKED) {
            app->activeChannel = 'R';
            InvalidateRect(hwnd, nullptr, FALSE);
        } else if (id == IDC_BTN_LOSS_MAP && code == BN_CLICKED) {
            app->showLossMap = !app->showLossMap;
            InvalidateRect(hwnd, nullptr, FALSE);
        } else if (id == IDC_BTN_TEST_BMP && code == BN_CLICKED) {
            app->source = BmpCodec::createSample(app->sampleVariant++);
            app->recompute();
        } else if (id == IDC_BTN_LOAD_BMP && code == BN_CLICKED) {
            wchar_t fileBuf[MAX_PATH]{};
            OPENFILENAMEW ofn{};
            ofn.lStructSize = sizeof(ofn);
            ofn.hwndOwner = hwnd;
            ofn.lpstrFilter = L"BMP изображения (*.bmp)\0*.bmp\0Все файлы (*.*)\0*.*\0";
            ofn.lpstrFile = fileBuf;
            ofn.nMaxFile = MAX_PATH;
            ofn.Flags = OFN_FILEMUSTEXIST | OFN_PATHMUSTEXIST;

            if (GetOpenFileNameW(&ofn)) {
                RgbImage loaded;
                std::string errMsg;
                if (BmpCodec::loadBmpFile(fileBuf, loaded, errMsg)) {
                    app->source = std::move(loaded);
                    app->recompute();
                } else {
                    MessageBoxA(hwnd, errMsg.c_str(), "Ошибка загрузки BMP", MB_ICONERROR);
                }
            }
        } else if (id == IDC_BTN_SAVE_BMP && code == BN_CLICKED) {
            wchar_t fileBuf[MAX_PATH] = L"fourier_restored_24bit.bmp";
            OPENFILENAMEW ofn{};
            ofn.lStructSize = sizeof(ofn);
            ofn.hwndOwner = hwnd;
            ofn.lpstrFilter = L"24-bit BMP (*.bmp)\0*.bmp\0";
            ofn.lpstrFile = fileBuf;
            ofn.nMaxFile = MAX_PATH;
            ofn.lpstrDefExt = L"bmp";
            ofn.Flags = OFN_OVERWRITEPROMPT;

            if (GetSaveFileNameW(&ofn)) {
                const RgbImage& targetImg = app->showLossMap ? app->result.lossMap : app->result.restored;
                std::string errMsg;
                if (!BmpCodec::saveBmp24File(fileBuf, targetImg, errMsg)) {
                    MessageBoxA(hwnd, errMsg.c_str(), "Ошибка сохранения BMP", MB_ICONERROR);
                }
            }
        }
        return 0;
    }

    case WM_PAINT: {
        if (app) {
            paintWindow(app, hwnd);
        }
        return 0;
    }

    case WM_ERASEBKGND:
        return 1;

    case WM_DESTROY:
        PostQuitMessage(0);
        return 0;

    default:
        return DefWindowProc(hwnd, msg, wParam, lParam);
    }
}

int WINAPI WinMain(HINSTANCE hInstance, HINSTANCE, LPSTR, int nCmdShow) {
    INITCOMMONCONTROLSEX icc{};
    icc.dwSize = sizeof(icc);
    icc.dwICC = ICC_BAR_CLASSES;
    InitCommonControlsEx(&icc);

    const char* kClassName = "FourierJpegWinApiClass";
    WNDCLASSEXA wc{};
    wc.cbSize = sizeof(wc);
    wc.lpfnWndProc = WndProc;
    wc.hInstance = hInstance;
    wc.hCursor = LoadCursor(nullptr, IDC_ARROW);
    wc.hbrBackground = reinterpret_cast<HBRUSH>(COLOR_WINDOW + 1);
    wc.lpszClassName = kClassName;

    if (!RegisterClassExA(&wc)) {
        MessageBoxA(nullptr, "Не удалось зарегистрировать класс окна WinAPI.", "Критическая ошибка", MB_ICONERROR);
        return 1;
    }

    AppState app;
    HWND hwnd = CreateWindowExA(
        0,
        kClassName,
        "FourierJPEG — 2D FFT и 2D DCT сжатие (C++ / Win32 API)",
        WS_OVERLAPPEDWINDOW | WS_CLIPCHILDREN,
        CW_USEDEFAULT, CW_USEDEFAULT,
        1340, 780,
        nullptr,
        nullptr,
        hInstance,
        &app);

    if (!hwnd) {
        MessageBoxA(nullptr, "Не удалось создать главное окно приложения.", "Критическая ошибка", MB_ICONERROR);
        return 1;
    }

    ShowWindow(hwnd, nCmdShow);
    UpdateWindow(hwnd);

    MSG msg{};
    while (GetMessage(&msg, nullptr, 0, 0) > 0) {
        TranslateMessage(&msg);
        DispatchMessage(&msg);
    }

    return static_cast<int>(msg.wParam);
}