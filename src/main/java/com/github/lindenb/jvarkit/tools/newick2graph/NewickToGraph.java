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
package com.github.lindenb.jvarkit.tools.newick2graph;

import java.io.PrintWriter;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import javax.xml.stream.XMLOutputFactory;
import javax.xml.stream.XMLStreamException;
import javax.xml.stream.XMLStreamWriter;

import com.beust.jcommander.Parameter;
import com.github.lindenb.jvarkit.gexf.GexfConstants;
import com.github.lindenb.jvarkit.jcommander.Launcher;
import com.github.lindenb.jvarkit.jcommander.Program;
import com.github.lindenb.jvarkit.lang.StringUtils;
import com.github.lindenb.jvarkit.log.Logger;
import com.github.lindenb.jvarkit.newick.NewickTree;

@Program(name="newick2graph",
description="convert newick to xml,json,etc",
keywords= {"newick"},
modificationDate="20261124",
creationDate = "20261124",
jvarkit_amalgamion = true
)
public class NewickToGraph extends Launcher {
	private static final Logger LOG = Logger.of(NewickToGraph.class);

	private enum Format {gexf};
	@Parameter(names={"-o","--output"},description=OPT_OUPUT_FILE_OR_STDOUT)
	private Path outputFile = null;
	@Parameter(names={"-f","--format"},description="output format")
	private Format format = Format.gexf;

	private void writeAsGexf(PrintWriter out,final NewickTree tree) throws XMLStreamException {
		final XMLOutputFactory xof=XMLOutputFactory.newFactory();
		final XMLStreamWriter w= xof.createXMLStreamWriter(out);
		w.writeStartDocument("UTF-8", "1.0");
		w.writeStartElement("gexf");
		w.writeAttribute("xmlns", GexfConstants.XMLNS);
		w.writeAttribute("xmlns:xsi", "http://www.w3.org/2001/XMLSchema-instance");
		w.writeAttribute("xsi:schemaLocation",GexfConstants.XSI_SCHEMA_LOCATION);
		w.writeAttribute("version", GexfConstants.VERSION);
		w.writeStartElement("meta");
		  w.writeAttribute("lastmodifieddate",StringUtils.now());
		  w.writeStartElement("creator");
		  w.writeCharacters("NewickToGraph  by Pierre Lindenbaum");
		  w.writeEndElement();
		 
		  w.writeStartElement("description");
		  w.writeCharacters("");
		  w.writeEndElement();
		
		w.writeEndElement();//meta
		  
		  w.writeStartElement("graph");
		  w.writeAttribute("mode", "static");
		  w.writeAttribute("defaultedgetype", "directed");
		  
		  w.writeStartElement("attributes");
		  w.writeAttribute("class", "node");
		  w.writeAttribute("mode", "static");
		  w.writeEndElement();//attributes
			
		  w.writeStartElement("attributes");                                                                                     
		  w.writeAttribute("class", "edge");
		  w.writeAttribute("mode", "static");
			  
          w.writeEmptyElement("attribute");
			w.writeAttribute("id", "0");
			w.writeAttribute("title", "label");
			w.writeAttribute("type", "string");
	      w.writeEmptyElement("attribute");
			w.writeAttribute("id", "1");
			w.writeAttribute("title", "title");
			w.writeAttribute("type", "string");
		  w.writeEmptyElement("attribute");
			w.writeAttribute("id", "2");
			w.writeAttribute("title", "pubdate");
			w.writeAttribute("type", "string");
			
          w.writeEndElement();//attributes
		  
          
          
          	
		  
		  w.writeStartElement("nodes");
		  
		  final Map<NewickTree.Node,String> node2id=new HashMap<>(tree.size());
		  for(NewickTree.Node r: tree.getAllNodes()) {
			  	node2id.put(r,"n"+node2id.size());
		  		}
		  
		  for(NewickTree.Node r: node2id.keySet()) {
			w.writeStartElement("node");
			w.writeAttribute("id",node2id.get(r));
			if(r.hasLabel())
				{
				w.writeAttribute("label",r.getLabel().get());
				}
			else
				{
				w.writeAttribute("label",node2id.get(r));
				}
			
			//w.writeEndElement();//attvalues
			w.writeEndElement();//node
		 	}
		  w.writeEndElement();//nodes
		
		  
		  w.writeStartElement("edges");
		  for(NewickTree.Node parent: tree.getAllNodes()) {
			 final String parent_id= node2id.get(parent);
			for(NewickTree.Node c=parent.getFirstChild(); c!=null;c=c.getNextSibling())
				{
				 final String child_id= node2id.get(c);

				w.writeStartElement("edge");
				w.writeAttribute("id","E"+parent_id+"_"+child_id);
				w.writeAttribute("type","directed");
				w.writeAttribute("source",parent_id);
				w.writeAttribute("target",child_id);
				if(c.hasDistance()) {
					w.writeAttribute("weight",String.valueOf(c.getDistance().getAsDouble()));
					}
				w.writeEndElement();
				}
		 	}
		  w.writeEndElement();//edges
		  
		  w.writeEndElement();//graph

		
		w.writeEndElement();//gexf
		w.writeEndDocument();
		w.flush();
		}
	
	@Override
	public int doWork(final List<String> args) {
		try {
			final String input = oneFileOrNull(args);
			final NewickTree tree;
			if(StringUtils.isBlank(input)) {
				tree = NewickTree.parse(stdin());
				}
			else
				{
				tree = NewickTree.parse(Paths.get(input));
				}
			LOG.debug(tree.getRoot().toString());
			try(PrintWriter out=super.openPathOrStdoutAsPrintWriter(outputFile)) {
				switch(format) {
					case gexf: writeAsGexf(out,tree);break;
					default: LOG.error("undefined format");return -1;
					}
				out.flush();
				}
			return 0;
			}
		catch(Throwable err) {
			LOG.error(err);
			return -1;
			}
		}
	
	public static void main(String[] args) {
		new NewickToGraph().instanceMainWithExit(args);

	}

}
