package ddl;

import java.nio.file.Path;

import parse.LineParser1;

/** Checked numeric fields shared by DDL file readers. */
final class DDLTableFields{
	private DDLTableFields(){}

	/** Reads a nonnegative ASCII decimal without allocating a string for each table row. */
	static long numericField(LineParser1 lp, int column, long max, String name, Path path){
		lp.setBounds(column);
		final byte[] line=lp.line();
		int i=lp.a();
		final int end=lp.b();
		if(i<end && line[i]=='-'){i++; max=0;} // Preserve the accepted spelling -0.
		if(i<end){
			final long quotient=max/10, remainder=max%10;
			long value=0;
			for(; i<end; i++){
				final int digit=line[i]-'0';
				if(digit<0 || digit>9 || value>quotient || (value==quotient && digit>remainder)){break;}
				value=value*10+digit;
			}
			if(i==end){return value;}
		}
		throw new IllegalArgumentException("Invalid "+name+" in "+path+": "+lp.parseString(column));
	}
}
