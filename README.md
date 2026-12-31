# Metamorph (VST3 sidechain morpher)
## Build
Needs CMake 3.22+ and a C++17 compiler (Visual Studio 2022 or Xcode).

    cmake -B build -DCMAKE_BUILD_TYPE=Release
    cmake --build build --config Release

Or push this folder to a GitHub repo: the Actions tab builds Windows and macOS VST3s for download.
Copy Metamorph.vst3 to C:\Program Files\Common Files\VST3 or ~/Library/Audio/Plug-Ins/VST3.

## Use
Put it on track A, route track B to its sidechain, automate Morph from 0 to 1.
JUCE is licensed AGPLv3 or commercially; check this before distributing.
