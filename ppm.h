/******************************************************************************\
*  ppm.h                                                                       *
*                                                                              *
*  A class that encapsulates writing a PPM file.                               *
*  Includes support for depth testing via a depth buffer, and support for      *
*  interpolation from a provided color palette.                                *
*                                                                              *
*              Written by A.N.                                  09-07-2026     *
*                                                                              *
\******************************************************************************/

#pragma once

#include "defs.h"
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <mdspan>
#include <ostream>
#include <sstream>

static constexpr unsigned FONT_ATLAS_WIDTH = 128;
static constexpr unsigned FONT_ATLAS_HEIGHT = 64;
static constexpr unsigned FONT_GYLPH_WIDTH = 5;
static constexpr unsigned FONT_GYLPH_HEIGHT = 7;
static constexpr unsigned FONT_VERTICAL_MARGIN = 1;
static constexpr unsigned FONT_VERTICAL_GAP = 2;
static constexpr unsigned FONT_HORIZONTAL_MARGIN = 1;
static constexpr unsigned FONT_HORIZONTAL_GAP = 2;
static constexpr unsigned FONT_GYLPS_PER_ROW = 18;
static constexpr unsigned char fontData[] = {
#embed "./assets/font.ppm"
};

static constexpr std::array< uint32_t, 2 > fontPalette = {
    0x000000FF,
    0xFFFFFFFF
};

static constexpr std::array< uint32_t, 7 > defaultPalette = {
    {
        0x000080FF,
        0x0080FFFF,
        0x8000FFFF,
        0xFF0080FF,
        0xFF8000FF,
        0xFFFF00FF,
        0xFFFFFFFF
    }
};

template <typename T>
constexpr T ensureBigEndian(T value) noexcept {
    if constexpr ( std::endian::native == std::endian::little )
        return std::byteswap( value );
    return value;
}

struct alignas( std::uint32_t ) ColorStruct {
    uint8_t r : 8;
    uint8_t g : 8;
    uint8_t b : 8;
    uint8_t : 8;
    public:

        ColorStruct( uint32_t val ) {
            val = ensureBigEndian( val );
            r = val & 0xFF;
            g = (val >> 8) & 0xFF;
            b = (val >> 16) & 0xFF;
        }

        ColorStruct( double t ) {
            if ( t < 0 ) {
                r = g = b = 0;
                return;
            }

            t = std::clamp( t, 0.0, 1.0 );
            constexpr std::size_t N = defaultPalette.size() - 1;

            double p = t * N;
            std::size_t i = std::min(
                    static_cast<std::size_t>(p),
                    N - 1
                    );

            double f = p - i;

            ColorStruct c1( defaultPalette[ i ] ) ;
            ColorStruct c2( defaultPalette[ i + 1 ] );

            r = c1.r * (1.0 - f) + c2.r * f;
            g = c1.g * (1.0 - f) + c2.g * f;
            b = c1.b * (1.0 - f) + c2.b * f;
        }

        ColorStruct( double t, std::span< const uint32_t > palette ) {
            if ( t < 0 ) {
                r = g = b = 0;
                return;
            }

            t = std::clamp( t, 0.0, 1.0 );
            std::size_t N = palette.size() - 1;

            double p = t * N;
            std::size_t i = std::min(
                    static_cast<std::size_t>(p),
                    N - 1
                    );

            double f = p - i;

            ColorStruct c1( palette[ i ] ) ;
            ColorStruct c2( palette[ i + 1 ] );

            r = c1.r * (1.0 - f) + c2.r * f;
            g = c1.g * (1.0 - f) + c2.g * f;
            b = c1.b * (1.0 - f) + c2.b * f;
        }
    static uint32_t RGB( uint8_t r, uint8_t g, uint8_t b )
    {
        return ensureBigEndian( r | ( g << 8 ) | ( b << 16 ) );
    }

};

template < std::size_t height, std::size_t width >
class PpmImgClass;


template <std::size_t height, std::size_t width>
std::ostream &operator<<( std::ostream &stream, PpmImgClass< height, width > &img )
{
    const auto view = img.getView();
    stream << "P6\n"; /* Write magic number first, include white space. */
    stream << width << "\t" << height << "\n"; /* Write width and height, seperated by tab, then white space at the end. */
    stream << "255\n"; /* Include the maximal color value. */
    /* Write raster of pixels, height rows, row by row, left to right. */
    for ( std::size_t i = 0; i < height; ++i ) {
        for ( std::size_t j = 0; j < width; ++j ) {
            ColorStruct c( view[ i, j ].colour, img.palette );
            char buff[3] = { static_cast< char >( c.r ), static_cast< char >( c.g ), static_cast< char >( c.b ) };
            stream.write( buff, 3 );
        }
    }
    return stream;
}

struct PpmPixelStruct 
{
    RealType colour = -1;
    RealType depth = -INFINITY;

    /* Not an assignment copyer, it just does the depth logic.. */
    PpmPixelStruct &operator=( const PpmPixelStruct &other ) 
    {
        if ( other.depth <= depth )
            return *this;
        this -> depth = other.depth;
        this -> colour = other.colour;
        return *this;
    }

};

template < std::size_t height, std::size_t width >
class PpmImgClass {
    private:
        std::span< const uint32_t > palette;
        std::array< PpmPixelStruct, width * height > grid;
    public:

        /* Load a ppm from binary data. */
        PpmImgClass( const unsigned char *data, std::size_t size )
            : palette( defaultPalette )
        {
            std::string header(
                    reinterpret_cast< const char* >( data ), size
                    );

            std::istringstream stream( header );

            std::string magic;
            unsigned w, h, maxVal;

            stream >> magic >> w >> h >> maxVal;

            if ( magic != "P6" || w != width ||
                    h != height || maxVal != 255 )
                throw std::runtime_error( "Invalid PPM." );

            std::size_t offset = header.find( "255" ) + 3;

            while ( std::isspace( data[ offset ] ) )
                ++offset;

            for ( std::size_t i = 0; i < width * height; ++i ) {
                unsigned char r = data[ offset++ ];
                unsigned char g = data[ offset++ ];
                unsigned char b = data[ offset++ ];

                grid[ i ].colour = ( r || g || b ) ? 1 : 0;
                grid[ i ].depth = INFINITY;
            }
        }

        PpmImgClass() : palette( defaultPalette  )
        {
            for ( std::size_t i = 0; i < height * width ; ++i ) 
                grid[ i ] = { -1, -INFINITY };
        }

        [[ nodiscard ]] 
            auto getView() noexcept
        {
            return std::mdspan( grid.data(), height, width );
        }

        void setPalette( const auto &palette ) noexcept
        {
            this -> palette = std::span( palette );
        }

        friend std::ostream &operator<< < height, width >( std::ostream &stream, PpmImgClass< height, width > &img );
};

struct UvCoordsStruct
{
    RealType uMin, uMax, vMin, vMax;
};

class FontAtlas {
    private:
        PpmImgClass<
            FONT_ATLAS_HEIGHT,
            FONT_ATLAS_WIDTH
        > ppm;

    public:
        FontAtlas() : ppm( fontData, sizeof( fontData ) / sizeof( fontData[ 0 ] ) )
        {
            ppm.setPalette( fontPalette );
        }



        [[nodiscard]] UvCoordsStruct query( char c )
        {
            if (c < ' ' || c > '~')
                return {0, 0, 0, 0};

            unsigned index = static_cast<unsigned char>(c) - ' ';

            unsigned x = FONT_HORIZONTAL_MARGIN +
                (index % FONT_GYLPS_PER_ROW) *
                (FONT_GYLPH_WIDTH + FONT_HORIZONTAL_GAP);

            unsigned y = FONT_VERTICAL_MARGIN +
                (index / FONT_GYLPS_PER_ROW) *
                (FONT_GYLPH_HEIGHT + FONT_VERTICAL_GAP);

            return {
                (static_cast<RealType>(x) + 0.5) / FONT_ATLAS_WIDTH,
                (static_cast<RealType>(x + FONT_GYLPH_WIDTH) - 0.5) / FONT_ATLAS_WIDTH,
                (static_cast<RealType>(y) + 0.5) / FONT_ATLAS_HEIGHT,
                (static_cast<RealType>(y + FONT_GYLPH_HEIGHT) - 0.5) / FONT_ATLAS_HEIGHT
            };
        }
        auto getView() noexcept
        {
            return ppm.getView();
        }
};
