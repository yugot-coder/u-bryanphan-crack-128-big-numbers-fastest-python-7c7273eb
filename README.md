# Crack 128 Big Numbers: Fastest Python Factorer

make.fun entry for `u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb`.

`main.py` (Python 3.13, standard library only, deterministic) reads the
single case in `/input/<id>.in` (falling back to stdin locally) and writes
the prime factors of each of up to 128 integers below 2^62, in
non-decreasing order, to `/output/<id>.out`.

Method, aimed at least CPU time:

- One gcd against the primorial of the primes up to 1000 strips every
  small factor in a single C-level call.
- Deterministic Miller-Rabin for 64-bit integers (the seven known bases,
  fewer for smaller inputs) recognises primes, including the strong
  pseudoprimes weak tests misjudge.
- Perfect squares and cubes are split exactly with `isqrt` / a verified
  cube root, so prime powers never reach the rho walk.
- Remaining composites are factored by Pollard-Brent walks batched
  through the Chinese remainder theorem: one walk modulo the product of
  a group of moduli advances the walk modulo every modulus at once, and
  a gcd against the product reveals whichever modulus collided first.
  Duplicate inputs are factored once.

Run: `python3 -P -s main.py`
