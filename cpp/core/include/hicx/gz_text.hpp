// Buffered text input and output that handle gzip transparently.
//
// LineReader reads a gzipped or a plain file line by line (the two magic bytes
// decide, as hicmatrix.utilities.opener does). TextWriter writes a gzip file
// (compression level 9, as gzip.open(..., 'wt') does) or a plain one through
// one buffering path. Both were private to text_formats.cpp; the structural
// variant tools (hicx::sv, hicMoleculeWalks) read and write the same kinds of
// files and use them from here.

#ifndef HICX_GZ_TEXT_HPP
#define HICX_GZ_TEXT_HPP

#include <cstdio>
#include <string>
#include <vector>

namespace hicx::text {

// One complete gzip member (RFC 1952) holding `data`. Members can be
// concatenated into a valid gzip file, which is how a writer with several
// threads compresses independent blocks (gzip.open and zcat read all members).
[[nodiscard]] std::string gzip_member(const std::string& data, int level = 9);

class LineReader {
  public:
    // Throws std::runtime_error when the file cannot be opened.
    explicit LineReader(const std::string& path);
    LineReader(const LineReader&) = delete;
    LineReader& operator=(const LineReader&) = delete;
    ~LineReader();

    // Returns false at end of file. The trailing newline is stripped; a final
    // line without one is still returned.
    bool next(std::string& line);

  private:
    std::string path_;
    void* file_ = nullptr;  // zlib gzFile
    std::vector<char> buffer_ = std::vector<char>(1u << 20);
    std::size_t filled_ = 0;
    std::size_t position_ = 0;
};

class TextWriter {
  public:
    TextWriter(const std::string& path, bool compressed);
    TextWriter(const TextWriter&) = delete;
    TextWriter& operator=(const TextWriter&) = delete;
    ~TextWriter();

    void write(const std::string& text);
    void write(char character);
    // Writes the buffer out; throws std::runtime_error on a write error.
    void flush();
    // Flushes and closes; the destructor swallows errors, this reports them.
    void close();

  private:
    static constexpr std::size_t kFlushAt = 1u << 20;
    std::string path_;
    void* gz_ = nullptr;
    std::FILE* plain_ = nullptr;
    std::string buffer_;
};

}  // namespace hicx::text

#endif  // HICX_GZ_TEXT_HPP
