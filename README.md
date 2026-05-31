# Lazy BigInt (C++23)

Header-only lazy BigInt library using expression templates.

Features:
- Lazy addition, subtraction, multiplication (via FFT), division.
- Expression templates: operations are evaluated only when `eval(...)` is called.

Build & run:

```bash
mkdir build && cd build
cmake ..
cmake --build .
./lazy_bigint
```
