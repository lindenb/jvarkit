/*
The MIT License (MIT)

Copyright (c) 2026 Pierre Lindenbaum

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.


*/
package com.github.lindenb.jvarkit.localdb;

import java.io.ByteArrayInputStream;
import java.io.Closeable;
import java.io.EOFException;
import java.io.File;
import java.io.FileOutputStream;
import java.io.IOException;
import java.io.InputStream;
import java.io.OutputStream;
import java.io.RandomAccessFile;
import java.nio.file.Path;
import java.util.AbstractList;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.NoSuchElementException;

import com.github.lindenb.jvarkit.lang.HasName;
import com.github.lindenb.jvarkit.util.LongList;

import htsjdk.samtools.util.BinaryCodec;
import htsjdk.samtools.util.CloseableIterator;
import htsjdk.samtools.util.IOUtil;
import htsjdk.samtools.util.RuntimeIOException;
import htsjdk.samtools.util.SortingCollection;

public class LocalDB {
public static interface Type {
	
	}


private abstract static class AbstractType  implements Type , Comparator<Object>{
	protected final BinaryCodec bc=new BinaryCodec();
	public abstract int sizeOf();
	public abstract void write(OutputStream os,Object o) throws IOException;
	public abstract Object read(InputStream in) throws IOException;
	protected void readFully(InputStream in,byte[] array) throws IOException {
		in.readNBytes(array, 0, array.length);
		}
	}
private static class CStringType extends AbstractType {
	private final int size;
	CStringType(final int size) {
		this.size=size;
		}
	@Override
	public int sizeOf() {
		return size;
		}
	@Override
	public Object read(InputStream in) throws IOException {
		final byte[] array = new byte[size];
		readFully(in,array);
		int end=array.length;
		while(end>0 && array[end-1]==(byte)0) {
			--end;
			}
		return new String(array,0,end);
		}
	@Override
	public void write(OutputStream os, Object o) throws IOException {
		final String s=String.class.cast(o);
		final byte[] array = s.getBytes();
		if(array.length>size) throw new IOException("string longer than expected max length:"+s+" vs "+this.size);
		if(array.length==size) {
			os.write(array);
			}
		else
			{
			final byte[] buffer=new byte[this.size];
			Arrays.fill(buffer,(byte)0);
			System.arraycopy(array, 0, buffer, 0, array.length);
			os.write(buffer);
			}
		}
	@Override
	public int compare(Object o1, Object o2) {
		return String.class.cast(o1).compareTo( String.class.cast(o2));
		}
	}


public static final Type BOOLEAN_TYPE = new AbstractType() {
	@Override
	public Object read(InputStream in) throws IOException {
		bc.setInputStream(in);
		byte b= bc.readByte();
		return b==1;
		}
	@Override
	public void write(OutputStream os, Object o) throws IOException {
		bc.setOutputStream(os);
		bc.writeByte(Boolean.class.cast(o).equals(Boolean.TRUE)?1:0);
		}
	@Override
	public int sizeOf() {
		return 1;
		}
	@Override
	public int compare(Object o1, Object o2) {
		return Boolean.class.cast(o1).compareTo( Boolean.class.cast(o2));
		}
	};


public static final Type BYTE_TYPE = new AbstractType() {
	@Override
	public Object read(InputStream in) throws IOException {
		bc.setInputStream(in);
		return bc.readByte();
		}
	@Override
	public void write(OutputStream os, Object o) throws IOException {
		bc.setOutputStream(os);
		bc.writeByte(Byte.class.cast(o));
		}
	@Override
	public int sizeOf() {
		return Byte.BYTES;
		}
	@Override
	public int compare(Object o1, Object o2) {
		return Byte.class.cast(o1).compareTo( Byte.class.cast(o2));
		}
	};


public static final Type SHORT_TYPE = new AbstractType() {
	@Override
	public Object read(InputStream in) throws IOException {
		bc.setInputStream(in);
		return bc.readShort();
		}
	@Override
	public void write(OutputStream os, Object o) throws IOException {
		bc.setOutputStream(os);
		bc.writeShort(Short.class.cast(o));
		}
	@Override
	public int sizeOf() {
		return Short.BYTES;
		}
	@Override
	public int compare(Object o1, Object o2) {
		return Short.class.cast(o1).compareTo( Short.class.cast(o2));
		}
	};

public static final Type INT_TYPE = new AbstractType() {
	@Override
	public Object read(InputStream in) throws IOException {
		bc.setInputStream(in);
		return bc.readInt();
		}
	@Override
	public void write(OutputStream os, Object o) throws IOException {
		bc.setOutputStream(os);
		bc.writeInt(Integer.class.cast(o));
		}
	@Override
	public int sizeOf() {
		return Integer.BYTES;
		}
	@Override
	public int compare(Object o1, Object o2) {
		return Integer.class.cast(o1).compareTo( Integer.class.cast(o2));
		}
	};

public static final Type LONG_TYPE = new AbstractType() {
	@Override
	public Object read(InputStream in) throws IOException {
		bc.setInputStream(in);
		return bc.readLong();
		}
	@Override
	public void write(OutputStream os, Object o) throws IOException {
		bc.setOutputStream(os);
		bc.writeLong(Long.class.cast(o));
		}
	@Override
	public int sizeOf() {
		return Long.BYTES;
		}
	@Override
	public int compare(Object o1, Object o2) {
		return Long.class.cast(o1).compareTo( Long.class.cast(o2));
		}
	};

public static final Type FLOAT_TYPE = new AbstractType() {
	@Override
	public Object read(InputStream in) throws IOException {
		bc.setInputStream(in);
		return bc.readFloat();
		}
	@Override
	public void write(OutputStream os, Object o) throws IOException {
		bc.setOutputStream(os);
		bc.writeFloat(Float.class.cast(o));
		}
	@Override
	public int sizeOf() {
		return Float.BYTES;
		}
	@Override
	public int compare(Object o1, Object o2) {
		return Float.class.cast(o1).compareTo( Float.class.cast(o2));
		}
	};

public static final Type DOUBLE_TYPE = new AbstractType() {
	@Override
	public Object read(InputStream in) throws IOException {
		bc.setInputStream(in);
		return bc.readDouble();
		}
	@Override
	public void write(OutputStream os, Object o) throws IOException {
		bc.setOutputStream(os);
		bc.writeDouble(Double.class.cast(o));
		}
	@Override
	public int sizeOf() {
		return Double.BYTES;
		}
	@Override
	public int compare(Object o1, Object o2) {
		return Double.class.cast(o1).compareTo( Double.class.cast(o2));
		}
	};

	
	
private static class Column implements HasName {
	String name;
	AbstractType type;
	int index;
	@Override
	public String getName() {
		return name;
		}
	}

private static class TupleComparator implements Comparator<TupleImpl> {
	Column column;
	boolean negate;
	@Override
	public int compare(TupleImpl t1, TupleImpl t2) {
		final Object a =  t1.get(column.index);
		final Object b =  t2.get(column.index);
		final int d = column.type.compare(a,b) * (negate?-1:1);
		return d;
		}
	}

public static Type makeCStringType(int size) {
	return new CStringType(size);
	}

private final List<Column> columns = new ArrayList<>();
private final Map<String,Column> name2column= new HashMap<>();
private final List<TupleComparator> comparators = new ArrayList<>();



public void addColumn(final String name,Type type) {
	if(name2column.containsKey(name)) throw new IllegalArgumentException("duplicate column "+name);
	final Column c = new Column();
	c.name=name;
	c.type=AbstractType.class.cast(type);
	c.index = this.columns.size();
	this.columns.add(c);
	}

public void addSortingKey(final String name,boolean inverse) {
	final TupleComparator cm=new TupleComparator();
	cm.column = this.name2column.get(name);
	cm.negate = inverse;
	if(cm.column==null) throw new NoSuchElementException("undefined column "+name);
	this.comparators.add(cm);
	}


public interface TupleWriter extends Closeable {
	public default void addRow(final Object[] row) {
		addRow(Arrays.asList(row));
		}
	
	public void addRow(List<Object> row);
	public long getNumberOfRecords();
	}
public interface Tuple extends List<Object> {
	public  Object get(String name);
	}

private class TupleImpl extends AbstractList<Object> implements Tuple {
	private Object[] array= new Object[LocalDB.this.columns.size()];
	
	public  Object get(String name) {
		final Column c = LocalDB.this.name2column.get(name);
		if(c==null) throw new NoSuchElementException(name);
		return get(c.index);
		}
	
	@Override
	public Object get(int index) {
		return array[index];
		}
	@Override
	public int size() {
		return array.length;
		}
	
	void write(OutputStream os) throws IOException {
		for(int i=0;i< LocalDB.this.columns.size();++i) {
			final Object o=this.array[i];
			LocalDB.this.columns.get(i).type.write(os,o);
			}
		}
	}


private  class TupleWriterImpl implements TupleWriter {
	private File fp;
	private SortingCollection<TupleImpl> sorter;
	private long n_records=0L;
	@Override
	public long getNumberOfRecords() {
		return n_records;
		}
	
	@Override
	public void addRow(final List<Object> row) {
		if(row.size()!=LocalDB.this.columns.size()) throw new IllegalArgumentException("got "+row.size()+" byt expected "+LocalDB.this.columns.size());
		final TupleImpl t=new TupleImpl();
		for(int i=0;i< row.size();++i) {
			t.array[i] = row.get(i);
			}
		sorter.add(t);
		++n_records;
		}
	
	@Override
	public void close() throws IOException {
		sorter.doneAdding();
		try(CloseableIterator<TupleImpl> iter= sorter.iterator()) {
			try(FileOutputStream w=new FileOutputStream(this.fp)) {
				while(iter.hasNext()) {
					final TupleImpl t = iter.next();
					t.write(w);
					}
				w.flush();
				}
			}
		sorter.cleanup();
		}
	}


private class TupleCodec implements SortingCollection.Codec<TupleImpl> {
	InputStream is;
	OutputStream os;
	@Override
	public void setInputStream(InputStream is) {
		this.is=is;
		}
	@Override
	public void setOutputStream(OutputStream os) {
		this.os=os;
		}
	@Override
	public TupleImpl decode() {
		try {
			return LocalDB.this.decode(is);
			}
		catch(EOFException err) {
			return null;
			}
		catch(Throwable err) {
			throw new RuntimeIOException(err);
			}
		}
	@Override
	public void encode(TupleImpl val) {
		try {
			val.write(this.os);
			}
		catch(IOException err) {
			throw new RuntimeIOException(err);
			}
		}
	@Override
	public TupleCodec clone()  {
		return new TupleCodec();
		}
}

private SortingCollection.Codec<TupleImpl> makeCodec() {
	return new TupleCodec();
	}
private Comparator<TupleImpl> makeComparator() {
	return (A,B)->{
		for(int i=0;i< comparators.size();i++) {
			int d = comparators.get(i).compare(A, B);
			if(d!=0) return d;
			}
		return 0;
		};
	}
public TupleWriter openTupleWriter(final File fp,final int maxRecordsInRAM,Path tmpDir) {
	final TupleWriterImpl w = new TupleWriterImpl();
	w.fp = fp;
	w.sorter = SortingCollection.newInstance(
			TupleImpl.class,
			makeCodec(),
			makeComparator(),
			maxRecordsInRAM,
			tmpDir
			);
	w.sorter.setDestructiveIteration(true);
	return w;
	}

private TupleImpl decode(InputStream in) throws IOException {
	final TupleImpl t=new TupleImpl();
	for(int i=0;i< this.columns.size();++i) {
		final Object o = this.columns.get(i).type.read(in);
		t.array[i]=o;
		}
	return t;
	}



public interface TupleReader extends LongList<Tuple>, Closeable {
	
	}

private class TupleReaderImpl implements TupleReader {
	private File file;
	private RandomAccessFile fp;
	private long n_records=0L;
	private int sizeof;
	private byte[] buffer;
	
	@Override
	public Tuple get(long idx) {
		if(idx<0 || idx>=n_records) throw new IndexOutOfBoundsException("0<="+idx+"<"+n_records);
		try {
			fp.seek(idx*this.sizeof);
			fp.readFully(buffer);
			try(ByteArrayInputStream bais=new ByteArrayInputStream(buffer)) {
				return LocalDB.this.decode(bais);
				}
			}
		catch(IOException err) {
			throw new RuntimeIOException(err);
			}
		}
	@Override
	public long size() {
		return n_records;
		}
	
	@Override
	public void close()  {
		try {
			fp.close();
			}
		catch(IOException err) {
			err.printStackTrace();
			}
		}
	}

public TupleReader openTupleReader(final File f) throws IOException {
	IOUtil.assertFileIsReadable(f);
	final TupleReaderImpl r = new TupleReaderImpl();
	r.file = f;
	r.sizeof = this.columns.stream().mapToInt(C->C.type.sizeOf()).sum();
	r.buffer = new byte[r.sizeof];
	long filesize = f.length();
	r.n_records = filesize/r.sizeof;
	r.fp=new RandomAccessFile(r.file,"r");
	return r;
	}

}
