#include "hicx/gz_text.hpp"

#include <zlib.h>

#include <cstring>
#include <stdexcept>

namespace hicx::text {
namespace {

[[noreturn]] void fail(const std::string& message) {
    throw std::runtime_error(message);
}

}  // namespace

LineReader::LineReader(const std::string& path) : path_(path) {
    // zlib's gz layer reads an uncompressed stream verbatim, so one code path
    // covers both.
    file_ = gzopen(path.c_str(), "rb");
    if (file_ == nullptr) {
        fail("cannot open " + path);
    }
    gzbuffer(static_cast<gzFile>(file_), 1u << 20);
}

LineReader::~LineReader() {
    if (file_ != nullptr) {
        gzclose(static_cast<gzFile>(file_));
    }
}

bool LineReader::next(std::string& line) {
    line.clear();
    while (true) {
        if (position_ < filled_) {
            const char* start = buffer_.data() + position_;
            const char* found =
                static_cast<const char*>(std::memchr(start, '\n', filled_ - position_));
            if (found != nullptr) {
                line.append(start, static_cast<std::size_t>(found - start));
                position_ += static_cast<std::size_t>(found - start) + 1;
                return true;
            }
            line.append(start, filled_ - position_);
            position_ = filled_;
        }
        const int read = gzread(static_cast<gzFile>(file_), buffer_.data(),
                                static_cast<unsigned>(buffer_.size()));
        if (read < 0) {
            fail("cannot read " + path_);
        }
        if (read == 0) {
            return !line.empty();
        }
        filled_ = static_cast<std::size_t>(read);
        position_ = 0;
    }
}

TextWriter::TextWriter(const std::string& path, bool compressed) : path_(path) {
    if (compressed) {
        // gzip.open(..., 'wt') uses compresslevel 9.
        gz_ = gzopen(path.c_str(), "wb9");
        if (gz_ == nullptr) {
            fail("cannot write " + path);
        }
    } else {
        plain_ = std::fopen(path.c_str(), "wb");
        if (plain_ == nullptr) {
            fail("cannot write " + path);
        }
    }
    buffer_.reserve(kFlushAt + 4096);
}

TextWriter::~TextWriter() {
    try {
        flush();
    } catch (const std::exception&) {  // NOLINT: a destructor cannot throw
    }
    if (gz_ != nullptr) {
        gzclose(static_cast<gzFile>(gz_));
    }
    if (plain_ != nullptr) {
        std::fclose(plain_);
    }
}

void TextWriter::write(const std::string& text) {
    buffer_ += text;
    if (buffer_.size() >= kFlushAt) {
        flush();
    }
}

void TextWriter::write(char character) {
    buffer_.push_back(character);
    if (buffer_.size() >= kFlushAt) {
        flush();
    }
}

void TextWriter::flush() {
    if (buffer_.empty()) {
        return;
    }
    if (gz_ != nullptr) {
        if (gzwrite(static_cast<gzFile>(gz_), buffer_.data(), static_cast<unsigned>(buffer_.size())) <= 0) {
            fail("cannot write " + path_);
        }
    } else if (std::fwrite(buffer_.data(), 1, buffer_.size(), plain_) != buffer_.size()) {
        fail("cannot write " + path_);
    }
    buffer_.clear();
}

void TextWriter::close() {
    flush();
    if (gz_ != nullptr) {
        const int status = gzclose(static_cast<gzFile>(gz_));
        gz_ = nullptr;
        if (status != Z_OK) {
            fail("cannot write " + path_);
        }
    }
    if (plain_ != nullptr) {
        const int status = std::fclose(plain_);
        plain_ = nullptr;
        if (status != 0) {
            fail("cannot write " + path_);
        }
    }
}

}  // namespace hicx::text
