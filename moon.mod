// Learn more about moon.mod configuration:
// https://docs.moonbitlang.com/en/latest/toolchain/moon/module.html
//
// To add a dependency, run this command in your terminal:
//   moon add moonbitlang/x
//
// Or manually declare it in `import`, for example:
// import {
//   "moonbitlang/x@0.4.6",
// }

name = "001-Elsa/moonlimit"

version = "0.2.2"

readme = "README.mbt.md"

repository = "https://github.com/001-Elsa/moonlimit"

license = "Apache-2.0"

keywords = [ "nngp", "ntk", "infinite-width", "kernel-dynamics" ]

preferred_target = "wasm"

description = "Compile neural architectures into infinite-width NNGP, grouped NTK, kernel dynamics and critical-region enclosures."

import {
  "CAIMEOX/moon_floating@0.3.1",
}
