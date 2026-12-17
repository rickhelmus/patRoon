Vendored implementation and provenance

- splash.cpp and splash.hpp are derived from spectra-hash/cpp/src in
  https://github.com/berlinguyinca/spectra-hash (upstream commit
  6b7cbb52c6ce1e2fab2ab64767bc1e34778d0ad5). The upstream BSD-3-Clause license
  and copyright notice are retained in LICENSE-spectra-hash.txt.
- picosha2.h is PicoSHA2 from https://github.com/okdshin/PicoSHA2. Its MIT
  license is retained in LICENSE-PicoSHA2.txt.

Compatibility changes to splash.cpp / splash.hpp

- OpenSSL SHA-256 was replaced with PicoSHA2, avoiding a system OpenSSL build
  dependency and supporting Windows and macOS package builds.
- SPLASH declarations and implementation are enclosed in the splash_cpp
  namespace to avoid global symbol/name collisions when built into patRoon.
- The hashing pipeline and SPLASH output algorithm are otherwise retained.
