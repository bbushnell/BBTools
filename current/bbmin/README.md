# BBMin

`bbmin.Minimizer` produces a sorted array of distinct, nonnegative hash codes from an ASCII DNA sequence. For each complete k-mer it hashes the greater of the forward and reverse-complement encodings. The window tracks the smallest eligible hash, choosing the rightmost k-mer on a tie. Once a hash is emitted, the scan resumes just after its selected k-mer.

Use `new Minimizer(k, window)` for the two-bit nucleotide encoder. Uppercase and lowercase A, C, G and T are equivalent. An undefined ASCII symbol interrupts k-mer construction. The window can still include complete k-mers seen on either side of that symbol. The three-argument constructor supplies packing dimensions; the lookup tables and rolling shifts implement nucleotide encoding only.

Call `minimize(String)` or `minimize(byte[])` for a single sequence. Repeated calls can reuse a `structures.LongList` and a `map.LongHashSet` with `minimize(byte[], LongList, LongHashSet)`. The method clears both scratch collections on entry and returns a separate array.
