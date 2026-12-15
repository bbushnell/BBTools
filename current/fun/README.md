# fun Package - Utility Tools and Experimental Functions
*Collection of utility classes, experimental algorithms, and testing tools for various computational tasks*

## Package Overview
The `fun` package contains diverse utility classes for mathematical calculations, disk performance analysis, pathfinding algorithms, genetic simulations, palindrome detection, and experimental data processing tools.

---

## Mathematical and Statistical Utilities

### Calc (Calc.java)
**Purpose**: Command-line statistical calculation tool that generates cumulative distribution statistics for bitwise-encoded integer combinations.

- **Key Features**:
  - Efficient bitwise statistical aggregation
  - Flexible command-line configuration
  - Configurable verbosity and output streaming
  - Performance timing and comprehensive error tracking

- **Usage**:
  ```bash
  java -cp current fun.Calc numstats=2 verbose=t
  ```

- **Technical Details**:
  - Accepts 0 through 6 statistics and enumerates all 2^(numStats*5) combinations
  - Supports custom statistical bucket configurations
  - Outputs cumulative percentage distribution to standard output

### Chance (Chance.java)
**Purpose**: Statistical probability calculator for calculating the likelihood of achieving a minimum number of successes in a given number of draws.

- **Core Function**: Performs Monte Carlo simulations to estimate the probability of achieving a specified number of successes across multiple experimental rounds

- **Key Features**:
  - Calculates probability using random sampling
  - Supports configurable parameters for draws, minimum successes, and probability
  - Uses thread-local random number generation for improved performance
  - Provides precise probability estimation through multiple simulation rounds

- **Technical Implementation**:
  - Utilizes Monte Carlo simulation method
  - Aggregates results across multiple simulation rounds
  - Outputs probability as a percentage with 6 decimal places

- **Example Invocation**:
  ```bash
  # Calculate probability of at least 3 successes in 10 draws with 0.5 probability
  java -cp current fun.Chance 10 3 0.5 100000
  ```

### ParseDouble (ParseDouble.java)
Compares two experimental byte-array parsers with Java's `Double.parseDouble()`.
Both fast paths assume simple ASCII decimals with digit sequences that fit in
`long` and may round differently from Java. Both delegate exponent notation to
Java, and `parseDouble2` also delegates starts outside the simple decimal grammar,
including signed `Infinity` and `NaN`.

Use `java fun.ParseDouble 1.25 100000` to run the comparison on a simple decimal.

---

## Probability and Simulation Tools

### ProbShared (ProbShared.java)

Estimates the chance of a match using rounded expected counts of distinct k-mers in each sequence. This is a heuristic.

### ProbShared2 (ProbShared2.java)

Generates two random DNA sequences per trial and tests whether their overlapping k-mer windows share a value. A set records which windows occur.

### ProbShared3 (ProbShared3.java)

Draws an independent random k-mer for each window position. Adjacent positions can therefore produce different match probabilities than the overlapping windows in ProbShared2. Both simulators accept k from 1 through 32 and a positive number of trials.

---

## System Performance and Analysis

### DiskBench (DiskBench.java)
**Purpose**: A sophisticated disk I/O performance benchmarking tool for measuring read, write, and read-write performance across multiple file I/O methods.

- **Key Features**:
  - **Flexible Benchmarking Modes**:
    - Read-only mode
    - Write-only mode
    - Simultaneous read-write mode
  - **Multiple I/O Method Support**:
    - ByteFile, QuickFile, TextFile
    - BufferedInputStream, FileInputStream
  - **Configurable Benchmark Parameters**:
    - Adjustable data size
    - Configurable number of passes
    - Multi-threaded performance testing
  - **Performance Reporting**:
    - Detailed timing information
    - Throughput calculations in MB/s

- **Sample Invocation**:
  ```bash
  java -cp current fun.DiskBench mode=rw data=1G passes=3 method=bytefile
  ```

### DiskSpaceAnalyzer (DiskSpaceAnalyzer.java)
**Purpose**: Recursive disk space analysis tool that generates an HTML report of directory sizes and storage utilization.

- **Core Function**: 
  - Recursively scans a root directory to calculate total file and subdirectory sizes
  - Generates a detailed HTML report showing disk usage across different directories

- **Key Features**:
  - **Recursive Directory Traversal**: Analyzes entire directory tree
  - **Size Calculation**: Computes total bytes for each directory and individual files
  - **HTML Reporting**: Creates visually formatted disk usage report
  - **Flexible Root Path**: Allows specifying custom root directory

- **Example Usage**:
  ```bash
  java -cp current fun.DiskSpaceAnalyzer /path/to/analyze
  # Generates disk_usage.html in current directory
  ```

---

## Algorithms and Data Structures

### FindPrimes (FindPrimes.java)

UMP45 implemented Brian Bushnell's prime-counting algorithm from his verbal description after the original implementation was lost. The program counts primes up to and including the supplied limit. For example, `java -cp current fun.FindPrimes 100` reports 25 primes.

### FindPath (FindPath.java)
**Purpose**: A lightweight graph pathfinding utility that computes the shortest path between nodes in an undirected graph.

- **Core Function**: 
  - Find the least total weight by revisiting nodes whenever a shorter route reaches them
  - Loads graph connectivity from a tab-separated text file
  - Supports finding paths between arbitrary nodes with minimal computational overhead

- **Key Features**:
  - Dynamic graph construction from input file
  - Shortest path computation with distance tracking
  - Bidirectional edge support (graph is undirected)
  - Provides detailed path output with node sequence and total distance

- **Command-Line Usage**:
  ```bash
  java -cp current fun.FindPath StartNode EndNode graph.txt
  ```

### MakeAdjacencyList (MakeAdjacencyList.java)
**Purpose**: Writes one tab-separated row per undirected edge, with two vertex names and a weight. Isolated vertices have no row.

- **Core Function**: Create a probabilistic graph with randomly generated edge weights between nodes

- **Key Features**:
  - Configurable number of nodes via `nodes` parameter (default 10)
  - Random edge generation with probability control (`prob` parameter, default 0.3)
  - Flexible edge weight range using `minlen` and `maxlen` parameters (default 5-25)
  - Deterministic graph generation using optional random seed

- **Example Command-Line Usage**:
  ```bash
  java -cp current fun.MakeAdjacencyList nodes=15 prob=0.4 minlen=10 maxlen=50 out=graph.txt
  ```

---

## Genetic Algorithms and Simulations

### Genetic (Genetic.java)
**Purpose**: Genetic algorithm implementation for solving optimization problems using evolutionary computation techniques.

- **Core Function**: Uses genetic algorithm principles to evolve solutions over multiple generations

- **Key Features**:
  - Population-based evolutionary optimization
  - Configurable mutation and crossover rates
  - Fitness-based selection mechanisms
  - Multi-generational solution evolution

### Life (Life.java)
Brian Bushnell wrote this single-threaded Java version of Conway's Game of Life to compare with the multithreaded version he wrote while learning Go.

- **Core Function**: 
  - Creates a 2D grid of cells that evolve through discrete generations based on specific neighborhood rules
  - Simulates cell life/death cycles using neighbor-based state transitions

- **Key Features**:
  - **Random Initialization**: Populates initial grid with live/dead cells based on provided probability
  - **Toroidal Grid**: Uses modular arithmetic to create wrap-around grid boundaries
  - **State Tracking**: Stops early if the new grid matches one of the ten most recent saved grids
  - **Terminal Visualization**: Prints grid state using '@' and space characters

- **Example Execution**:
  ```bash
  java -cp current fun.Life 40 20 100 0.25
  # Displays 40 rows of 20 cells, runs 100 rounds, 25% initial live probability
  ```

---

## String Processing and Analysis

### Palindrome (Palindrome.java)
**Purpose**: Advanced string processing utility for finding the longest palindrome in sequences with configurable mismatch tolerance and optional reverse complement support.

- **Core Function**: Locates the longest palindromic substring within input strings, with advanced matching capabilities including mismatch allowance and reverse complement detection.

- **Key Features**:
  - Finds longest palindrome with support for both even and odd-length palindromes
  - Configurable mismatch tolerance (maxMismatches parameter)
  - Optional reverse complement (rcomp) mode for biological sequence analysis
  - Supports multiple input methods: direct string, file input, command-line arguments

- **Command-Line Interface**:
  ```bash
  # Basic usage
  java -cp current fun.Palindrome "racecar"
  
  # With mismatch tolerance
  java -cp current fun.Palindrome 2 "abcdefg"
  
  # Reverse complement mode
  java -cp current fun.Palindrome rcomp "ATCG"
  ```

### Palindrome2 (Palindrome2.java)
**Purpose**: Advanced palindrome detection utility for identifying the longest palindromic substring with configurable mismatch tolerance and sequence processing.

- **Core Function**: Finds the longest palindromic substring with advanced features like mismatch allowance and complementary sequence detection.

- **Key Features**:
  - **Flexible Palindrome Detection**: Supports both odd and even-length palindrome detection
  - **Multiple Input Methods**: Direct string input, file-based sequence reading
  - **Advanced Palindrome Length Calculation**: Separate methods for odd and even-centered sequences
  - **Sequence Preprocessing**: Handles multi-sequence files with FASTA-like headers

### PalSim (PalSim.java)

Estimates how good a Palworld Pal's HP, Attack, and Defense talent rolls are together. Enter the three bonuses as fractions, in any order. For example, 0.1, 0.2, and 0.3 represent 10%, 20%, and 30%. If any input exceeds 0.3, the program treats all three as normalized rolls and multiplies each by 0.3.

The score is the product of the three stat multipliers. The `sim` output estimates the percentage of independently drawn random triples that score at or below the supplied roll. The `linear` output gives the average bonus as a percentage of the maximum. The optional fourth argument sets the number of trials (default 1,000,000).

```bash
java -cp current fun.PalSim 0.1 0.2 0.3 500000
```

---

## Data Processing Utilities

### Crunch (Crunch.java)
**Purpose**: File size aggregation utility for processing file metadata from a pipe-delimited input file.

- **Core Function**: Calculates total size of files matching specific criteria by parsing a metadata file

- **Key Features**:
  - Reads file metadata from pipe-delimited text file
  - Filters files containing 'F' in the 7th column
  - Aggregates total file size across matching files
  - Reports the total in bytes and whole tebibytes (TiB)

### Dongle (Dongle.java)
**Purpose**: Utility class for time-based encoding, decoding, and validation of long integer values using bitwise manipulation and rotation techniques.

- **Core Function**: Provides specialized encoding and decoding mechanisms for timestamps with built-in validation and parsing capabilities

- **Key Features**:
  - **Time Encoding**: Transforms timestamps using complex bitwise XOR and bit rotation operations
  - **Time Decoding**: Reverses the encoding process to retrieve original timestamp values
  - **Date Parsing**: Converts string representations of dates to millisecond timestamps
  - **Timestamp Validation**: Checks if a timestamp falls within a specified time range

### Merced (Merced.java)
**Purpose**: Demonstration and exploration of Java HashMap usage and basic object-oriented programming concepts in a fun, educational context.

- **Core Function**: Provides a lightweight example of key-value data structures and nested class design

- **Key Features**:
  - Nested `Person` class with demographic attributes
  - Commented examples using String keys and Integer values
  - Simple computational method for calculating personal "attractiveness"

---

## File metadata experiments

These programs compare ways to parse a pipe-delimited filesystem inventory. They read the size in field 4 and keep entries whose type in field 7 starts with F. The access-time variants also read field 12.

| Program | Experiment |
| --- | --- |
| Foo | Parses bytes directly and reports total size, mean, mode, and size percentiles. |
| Foo2 | Compares split-based and manual string parsing. Prints the sum of sizes, matching line count, and character count. |
| Foo3 | Uses a buffered character reader, stores size and access time in pairs, and compares split-based and manual parsers. |
| Foo4 | Reads bytes and retains separate file sizes and access-time pairs for sorting. |
| Foo5 | Uses a buffered character reader and packs access time and size into one long per file. |
| Foo6 | Reads bytes, parses fields by hand, and sorts the packed values. |
| Foo7 | Uses the same packed representation as Foo6 and uses LineParser1 by default. Set `lp2=t` to select LineParser2. |

Foo3 through Foo7 report size percentiles and cumulative volume at access-date percentiles. Foo5 through Foo7 compress the size in their packed representation, so large-file percentiles can be approximate.

---

## Package Usage
The fun package serves as a collection of:
- Mathematical and statistical calculation tools
- System performance analysis utilities
- Experimental algorithms and data processing tools
- Educational programming examples
- Specialized file analysis and metadata processing utilities
- Probabilistic simulation and modeling tools

## Performance Considerations
- Many utilities include performance benchmarking capabilities
- Monte Carlo simulations support configurable precision through iteration counts
- File processing tools offer both fast and thorough parsing strategies
- Memory-efficient implementations for large dataset processing

## Dependencies
- Relies on BBTools shared utilities and data structures
- Uses standard Java libraries for mathematical operations
- Integrates with file I/O utilities from the fileIO package
- Some utilities require specific input file formats

---
*Documentation generated using evidence-based analysis of source code*
