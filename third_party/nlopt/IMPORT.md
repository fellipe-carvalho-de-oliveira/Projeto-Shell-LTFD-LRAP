# NLopt source import

Upstream: https://github.com/stevengj/nlopt, v2.7.1, commit 09b3c2a6da71cabcb98d2c8facc6b83d2321ed71.

The previous Ubuntu CI used NLopt 2.7.1-5build2. This is the corresponding upstream release, not a claim of exact Debian patch/build identity. The 162 selected text files include the upstream CMake build, native C/C++ algorithm/API/util sources and their notices, plus original Fortran source and documentation adjacent to those implementations. Optional language bindings, separate upstream test suite, PDF manuals, images and repository CI are omitted. All 162 imported blob IDs were independently compared with the upstream tree and matched. See upstream-blob-sha1.json. No upstream numerical source modified.

The upstream COPYING and per-algorithm notices are retained. The combined library is LGPL-2.1-or-later because of the Luksan implementation; other components have their own notices. LGPL-2.1.txt reproduces the standard license text separately. The main project links the shared library to allow replacement, and does not imply any license change to project-owned sources. Public distribution remains subject to the applicable terms and project authorization.
