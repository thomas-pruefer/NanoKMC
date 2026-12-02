# Third-party notices

NanoKMC's first-party software is distributed under the [BSD-3-Clause licence](LICENSE).
The Windows review installation places the same three unmodified MSYS2 UCRT64 libraries beside each worker.
Their original notices accompany this source tree and the installation.

| Library | MSYS2 binary package | SHA-256 of the DLL |
|---|---|---|
| `libgcc_s_seh-1.dll` | `mingw-w64-ucrt-x86_64-gcc-libs` 16.2.0-3 | `80940372431cc76224dfda06e2d33f01e49af3b4e7c499c535be856ebcadd273` |
| `libstdc++-6.dll` | Same GCC package | `69200d6d96b903dac4c873031813485a0455828be8101479efc56008862420cc` |
| `libwinpthread-1.dll` | `mingw-w64-ucrt-x86_64-libwinpthread` 14.0.0.r283.ga7cb47123-1 | `0bf76de7b957fc1f87f8be9c8c46af4588db204b0600a3e7abe7243c790f8dfd` |

**GCC runtime.** The package identifies both shipped GCC libraries as GPL-3.0-or-later
with the GCC Runtime Library Exception 3.1. The exception gives additional permission
for target code combining independent modules and the runtime through an eligible
compilation process. The package's LGPL text pertains to libquadmath, which is outside
the NanoKMC runtime payload. Original package texts are [README](third-party/gcc-libs/README),
[COPYING3](third-party/gcc-libs/COPYING3), [COPYING.RUNTIME](third-party/gcc-libs/COPYING.RUNTIME)
and [COPYING.LIB](third-party/gcc-libs/COPYING.LIB).

**Windows binary-source delivery.** The companion for this revision is named
`NanoKMC-C04-windows-x64-runtime-sources.zip`. Use its manifest to identify the
two original source packages, their detached signatures, upstream source and
packaging patches. The GCC package is `mingw-w64-gcc-16.2.0-3.src.tar.zst`.
For a public Windows distribution, provide that matching companion beside the
binary at no additional charge and maintain equivalent access for recipients.
The private review records the verification and the public hosting gate.
[Official package source index](https://repo.msys2.org/mingw/sources/)

**winpthreads.** The pinned package metadata records MIT AND BSD-3-Clause-Clear.
Its actual notice includes the 2011 mingw-w64 project permission and the 2010 Lockless
Inc. redistribution conditions, attribution, non-endorsement condition and disclaimers.
Retain its complete text in distributed copies. The versioned MSYS2 source package
is `mingw-w64-winpthreads-14.0.0.r283.ga7cb47123-1.src.tar.zst`. [Original COPYING](third-party/libwinpthread/COPYING)

**External dependencies.** Windows supplies its UCRT and operating-system libraries.
Python runs the case interface. Matplotlib, NumPy, OVITO, Blender, the Atomic Blender
extension and RasMol are separate user-side dependencies for the relevant workflows.
The Windows installation contains no viewer, Python interpreter or third-party
Python environment. [Dependency guide](docs/stage12-dependencies.md)
