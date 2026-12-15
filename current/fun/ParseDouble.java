package fun;

import java.nio.charset.StandardCharsets;

/**
 * Benchmarks experimental byte-array parsers for simple ASCII decimals.
 * The decimal fast path accumulates each digit sequence in a long and may
 * round differently from Double.parseDouble.
 *
 * @author Brian Bushnell
 */
public class ParseDouble {
    // Lookup table for decimal multipliers
    /** Lookup table for decimal place multipliers, precomputed powers of 0.1 */
    private static final double[] DECIMAL_INV_MULT = new double[20];
    static {
        for(int i=0; i<DECIMAL_INV_MULT.length; i++) {
            DECIMAL_INV_MULT[i] = Math.pow(0.1, i);
        }
    }

    /**
     * Benchmarks custom parsers against Java's Double.parseDouble().
     * Tests performance with warmup cycles and validates results for correctness.
     * @param args Command-line arguments: [number_string] [iteration_count]
     */
    public static void main(String[] args) {
        if(args.length<2) {
            System.out.println("Usage: ParseDouble <number> <iterations>");
            return;
        }
        
        String valueStr = args[0];
        int iterations = Integer.parseInt(args[1]);
        
        System.out.println("Testing with value: " + valueStr);
        System.out.println("Iterations: " + iterations);
        
        // Warmup for fair JIT optimization
        System.out.println("Warming up...");
        for(int i=0; i<5; i++) {
            testCustomParser(valueStr, iterations/10);
            testCustomParser2(valueStr, iterations/10);
            testJavaParser(valueStr, iterations/10);
        }
        
        // Test custom parser
        long startTime = System.nanoTime();
        double customSum = testCustomParser(valueStr, iterations);
        long customTime = System.nanoTime() - startTime;
        
        // Test custom parser 2
        startTime = System.nanoTime();
        double customSum2 = testCustomParser2(valueStr, iterations);
        long customTime2 = System.nanoTime() - startTime;
        
        // Test Java parser
        startTime = System.nanoTime();
        double javaSum = testJavaParser(valueStr, iterations);
        long javaTime = System.nanoTime() - startTime;
        
        // Print results
        System.out.println("\nResults:");
        System.out.println("Custom parser time:  \t" + (customTime/1_000_000.0) + " ms");
        System.out.println("Custom parser time2: \t" + (customTime2/1_000_000.0) + " ms");
        System.out.println("Java parser time:    \t" + (javaTime/1_000_000.0) + " ms");
        System.out.println("Speed ratio:         \t" + (double)javaTime/customTime + "x");
        
        System.out.println("\nValidation sums:");
        System.out.println("Custom parser sum: " + customSum);
        System.out.println("Custom parser 2 sum: " + customSum2);
        System.out.println("Java parser sum: " + javaSum);
        System.out.println("Difference: " + Math.abs(customSum - javaSum));
    }
    
    /**
     * Performance test harness for the basic custom parser implementation.
     * @param valueStr String representation of number to parse
     * @param iterations Number of parsing iterations to perform
     * @return Sum of all parsed values for validation
     */
    private static double testCustomParser(String valueStr, int iterations) {
        byte[] bytes = valueStr.getBytes();
        double sum = 0;
        
        for(int i=0; i<iterations; i++) {
            sum += parseDouble(bytes, 0, bytes.length);
        }
        
        return sum;
    }
    
    /**
     * Performance test harness for the enhanced custom parser with special value handling.
     * @param valueStr String representation of number to parse
     * @param iterations Number of parsing iterations to perform
     * @return Sum of all parsed values for validation
     */
    private static double testCustomParser2(String valueStr, int iterations) {
        byte[] bytes = valueStr.getBytes();
        double sum = 0;
        
        for(int i=0; i<iterations; i++) {
            sum += parseDouble2(bytes, 0, bytes.length);
        }
        
        return sum;
    }
    
    /**
     * Performance test harness for Java's standard Double.parseDouble() method.
     * @param valueStr String representation of number to parse
     * @param iterations Number of parsing iterations to perform
     * @return Sum of all parsed values for validation
     */
    private static double testJavaParser(String valueStr, int iterations) {
        double sum = 0;
        
        for(int i=0; i<iterations; i++) {
            sum += Double.parseDouble(valueStr);
        }
        
        return sum;
    }
    
    // Custom parseDouble implementation
    /**
     * Parses an ASCII decimal with an optional minus sign and decimal point.
     * An exponent delegates to Java's parser. The decimal path assumes valid
     * input with integer and fractional digit sequences that fit in longs.
     *
     * @param array Byte array containing numeric string
     * @param a0 Starting index in array
     * @param b Ending index in array (exclusive)
     * @return Parsed double value
     */
    public static double parseDouble(final byte[] array, final int a0, final int b) {
        // Don't check for special values
        
        int a=a0;
        long upper=0;
        final byte z='0';
        long mult=1;
        if(array[a]=='-') {mult=-1; a++;}
        
        // Parse integer part
        for(; a<b; a++) {
            final byte c=array[a];
            if(c=='.') {break;}
            if(c=='e' || c=='E') {
                // Found exponent - use Java parser
                return Double.parseDouble(new String(array, a0, b-a0));
            }
            final int x=(c-z);
            upper=(upper*10)+x;
        }
        
        // Parse decimal part
        long lower=0;
        int places=0;
        for(a++; a<b; a++) {
            final byte c=array[a];
            if(c=='e' || c=='E') {
                // Found exponent - use Java parser
                return Double.parseDouble(new String(array, a0, b-a0));
            }
            final int x=(c-z);
            lower=(lower*10)+x;
            places++;
        }
        
        double d=mult*(upper+lower*(places<DECIMAL_INV_MULT.length?
                DECIMAL_INV_MULT[places]:Math.pow(0.1, places)));
        return d;
    }
    
    // Custom parseDouble implementation
    /**
     * Uses the decimal fast path for digit or decimal-point starts after an
     * optional minus sign. Java's parser handles other starts, including NaN
     * and Infinity with optional signs, and scientific notation.
     *
     * @param array Byte array containing numeric string
     * @param a0 Starting index in array
     * @param b Ending index in array (exclusive)
     * @return Parsed double value including special values
     */
    public static double parseDouble2(final byte[] array, final int a0, final int b) {
        final int start=(a0<b && array[a0]=='-' ? a0+1 : a0);
        if(start>=b || (array[start]!='.' && (array[start]<'0' || array[start]>'9'))) {
            return Double.parseDouble(new String(array, a0, b-a0, StandardCharsets.US_ASCII));
        }
        
        int a=a0;
        long upper=0;
        final byte z='0';
        long mult=1;
        if(array[a]=='-') {mult=-1; a++;}
        
        // Parse integer part
        for(; a<b; a++) {
            final byte c=array[a];
            if(c=='.') {break;}
            if(c=='e' || c=='E') {
                // Found exponent - use Java parser
                return Double.parseDouble(new String(array, a0, b-a0));
            }
            final int x=(c-z);
            upper=(upper*10)+x;
        }
        
        // Parse decimal part
        long lower=0;
        int places=0;
        for(a++; a<b; a++) {
            final byte c=array[a];
            if(c=='e' || c=='E') {
                // Found exponent - use Java parser
                return Double.parseDouble(new String(array, a0, b-a0));
            }
            final int x=(c-z);
            lower=(lower*10)+x;
            places++;
        }
        
        double d=mult*(upper+lower*(places<DECIMAL_INV_MULT.length?
                DECIMAL_INV_MULT[places]:Math.pow(0.1, places)));
        return d;
    }
}
