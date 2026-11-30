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
package com.github.lindenb.jvarkit.iterator;

import java.util.ArrayList;
import java.util.Iterator;
import java.util.List;
import java.util.function.BiPredicate;
import java.util.function.Supplier;

import htsjdk.samtools.util.PeekableIterator;

/** a special iterator accumulating items on equality */
public class EqualIterator<T> extends AbstractCloseableIterator<List<T>>
	{
	private final BiPredicate<T,T> comparator;
	private final PeekableIterator<T> delegate;
	private final Supplier<List<T>> list_maker = ()->new ArrayList<>();
	
	public EqualIterator(final Iterator<T> delegate,final BiPredicate<T,T> test_equality) {
		this.delegate = new PeekableIterator<>(delegate);
		this.comparator = test_equality;
		}

	/** construct EqualIterator with default 'equals' comparator */
	public EqualIterator(final Iterator<T> delegate) {
		this(delegate,(BiPredicate<T,T>)((A,B)->A.equals(B)));
		}
	
	protected boolean same(final T t1,final T t2) {
		return this.comparator.test(t1, t2);
	}
		
	@Override
	protected List<T> advance() {
		if(!delegate.hasNext()) return null;
		final List<T> L= list_maker.get();
		L.add(delegate.next());
		while(delegate.hasNext()) {
			final T rec2 = delegate.peek();
			if(!same(L.get(0),rec2)) {
				break;
				}
			L.add(delegate.next());
		}
		return L;
		}
	@Override
	public void close() {
		this.delegate.close();
		}
	}
