// Writes the synthetic coolers of sv_fixture.hpp: sv_fixture_gen PREFIX events|control|artefacts|insertion|telomere SEED
#include <cstdlib>
#include <cstring>
#include <iostream>

#include "sv_fixture.hpp"

int main(int argc, char** argv) {
    if (argc != 4) {
        std::cerr << "usage: sv_fixture_gen PREFIX events|control|artefacts|insertion|telomere SEED\n";
        return 2;
    }
    svfixture::write_pair(argv[1], std::strcmp(argv[2], "events") == 0 || std::strcmp(argv[2], "insertion") == 0, std::strtoull(argv[3], nullptr, 10),
                         std::strcmp(argv[2], "artefacts") == 0, std::strcmp(argv[2], "insertion") == 0 ? 1 : (std::strcmp(argv[2], "telomere") == 0 ? 2 : 0));
    return 0;
}
