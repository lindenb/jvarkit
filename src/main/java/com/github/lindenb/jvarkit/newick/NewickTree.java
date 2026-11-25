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
package com.github.lindenb.jvarkit.newick;

import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.io.Reader;
import java.nio.file.Path;
import java.util.Collections;
import java.util.HashSet;
import java.util.Iterator;
import java.util.Objects;
import java.util.Optional;
import java.util.OptionalDouble;
import java.util.Set;
import java.util.function.Consumer;

import com.github.lindenb.jvarkit.io.IOUtils;

/** Newick Tree */
public class NewickTree implements Iterable<NewickTree.Node> {
		public  interface Node {
			public int getId();
			public Optional<String> getLabel();
			public default boolean hasLabel() { return getLabel().isPresent();}
			public OptionalDouble getDistance();
			public default boolean hasDistance() { return getDistance().isPresent();}
			public Node getFirstChild();
			public Node getNextSibling();
			public Node getParentNode();
			public default boolean hasChildNode() { return getFirstChild()!=null;}
			/** get direct children, NOT all descendants */
			public default Set<Node> getChildren() { 
				if(!hasChildNode()) return Collections.emptySet();
				final Set<Node> set = new HashSet<>();
				for(Node c=getFirstChild();c!=null;c=c.getNextSibling()) {
					set.add(c);
					}
				return set;
				}
			
			public default void visit(Consumer<Node> consumer) {
				_visit(consumer,this);
				}
			};
		private final Node root;
		/* package */ NewickTree(final Node root) {
			this.root= Objects.requireNonNull(root);
			}
		
		public Node getRoot() {
			return this.root;
			}
		
		public Set<Node> getAllNodes() {
			final Set<Node> set=new HashSet<>();
			getRoot().visit(N->set.add(N));
			return set;
			}

		public int size() {
			final int[] c=new int[] {0};
			getRoot().visit(N->c[0]++);
			return c[0];
			}
		
		private static void _visit(final Consumer<Node> consumer,final Node node) {
			consumer.accept(node);
			for(Node c=node.getFirstChild();c!=null;c=c.getNextSibling()) {
				_visit(consumer,c);
				}
			}
		
		@Override
		public Iterator<Node> iterator() {
			return getAllNodes().iterator();
			}
		
		@Override
		public String toString() {
			return getRoot().toString();
			}
		
		public static NewickTree parse(Reader r) throws IOException {
			try {
				return new NewickParser(r).input();
				}
			catch(ParseException err) {
				throw new IOException(err);
				}
			}
		public static NewickTree parse(InputStream r) throws IOException {
			return parse(new InputStreamReader(r, "UTF-8"));
			}
		public static NewickTree parse(final Path p ) throws IOException {
			try(Reader r= IOUtils.openFileForReader(p)) {
				return parse(r);
				}
			}
}
