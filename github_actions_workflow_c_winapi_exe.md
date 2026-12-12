name: Build FourierJPEG C++ WinAPI .exe

on:
  workflow_dispatch:
  push:
    branches:
      - main

jobs:
  build-cpp-windows:
    runs-on: windows-latest

    steps:
      - name: Checkout repository
        uses: actions/checkout@v4

      - name: Setup MSVC Developer Command Prompt
        uses: ilammy/msvc-dev-cmd@v1

      - name: Compile FourierJPEG_WinAPI.exe with MSVC (C++17)
        run: |
          $cppFile = if (Test-Path "fourier_jpeg_winapi.cpp") { "fourier_jpeg_winapi.cpp" } else { "fourierjpeg_c_win32_api.cpp" }
          cl /nologo /std:c++17 /O2 /EHsc /utf-8 "$cppFile" /Fe:FourierJPEG_WinAPI.exe /link user32.lib gdi32.lib comdlg32.lib comctl32.lib

      - name: Upload C++ WinAPI .exe artifact
        uses: actions/upload-artifact@v4
        with:
          name: FourierJPEG-cpp-winapi-exe
          path: FourierJPEG_WinAPI.exe
          if-no-files-found: error