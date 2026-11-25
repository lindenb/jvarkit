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

import java.io.IOException;
import java.io.PrintWriter;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.List;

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
import com.google.gson.stream.JsonWriter;
/**
BEGIN_DOC


$ cat jeter.newick 
 (B:6.0,(A:5.0,C:3.0,E:4.0):5.0,D:11.0);

$ java -jar dist/jvarkit.jar newick2graph --format xml jeter.newick  | xmllint --format - 
<?xml version="1.0" encoding="UTF-8"?>
<node>
  <node name="B" distance="6.0"/>
  <node distance="5.0">
    <node name="A" distance="5.0"/>
    <node name="C" distance="3.0"/>
    <node name="E" distance="4.0"/>
  </node>
  <node name="D" distance="11.0"/>
</node>


$ java -jar dist/jvarkit.jar newick2graph --format gexf jeter.newick  | xmllint --format - 
<?xml version="1.0" encoding="UTF-8"?>
<gexf xmlns="http://www.gexf.net/1.3" xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance" xsi:schemaLocation="http://www.gexf.net/1.3 http://www.gexf.net/1.3/gexf.xsd" version="1.3">
  <meta lastmodifieddate="20261125_151128">
    <creator>NewickToGraph  by Pierre Lindenbaum</creator>
    <description/>
  </meta>
  <graph mode="static" defaultedgetype="directed">
    <attributes class="edge" mode="static">
      <attribute id="1" title="distance" type="float"/>
    </attributes>
    <nodes>
      <node id="n1" label=""/>
      <node id="n2" label="B"/>
      <node id="n3" label=""/>
      <node id="n4" label="A"/>
      <node id="n5" label="C"/>
      <node id="n6" label="E"/>
      <node id="n7" label="D"/>
    </nodes>
    <edges>
      <edge id="E0" type="directed" source="n2" target="n1" label="6.0">
        <attvalues>
          <attvalue for="1" value="6.0"/>
        </attvalues>
      </edge>
      <edge id="E1" type="directed" source="n3" target="n1" label="5.0">
        <attvalues>
          <attvalue for="1" value="5.0"/>
        </attvalues>
      </edge>
      <edge id="E2" type="directed" source="n7" target="n1" label="11.0">
        <attvalues>
          <attvalue for="1" value="11.0"/>
        </attvalues>
      </edge>
      <edge id="E3" type="directed" source="n4" target="n3" label="5.0">
        <attvalues>
          <attvalue for="1" value="5.0"/>
        </attvalues>
      </edge>
      <edge id="E4" type="directed" source="n5" target="n3" label="3.0">
        <attvalues>
          <attvalue for="1" value="3.0"/>
        </attvalues>
      </edge>
      <edge id="E5" type="directed" source="n6" target="n3" label="4.0">
        <attvalues>
          <attvalue for="1" value="4.0"/>
        </attvalues>
      </edge>
    </edges>
  </graph>
</gexf>

$ java -jar dist/jvarkit.jar newick2graph --format json jeter.newick 
{
  "children": [
    {
      "name": "B",
      "distance": 6.0
    },
    {
      "distance": 5.0,
      "children": [
        {
          "name": "A",
          "distance": 5.0
        },
        {
          "name": "C",
          "distance": 3.0
        },
        {
          "name": "E",
          "distance": 4.0
        }
      ]
    },
    {
      "name": "D",
      "distance": 11.0
    }
  ]
}
```

END_DOC
 */
@Program(name="newick2graph",
description="convert newick to xml,graphviz,etc",
keywords= {"newick"},
modificationDate="20261124",
creationDate = "20261124",
jvarkit_amalgamion = true
)
public class NewickToGraph extends Launcher {
	private static final Logger LOG = Logger.of(NewickToGraph.class);

	private enum Format {undefined,gexf,xml,graphviz,json};
	@Parameter(names={"-o","--output"},description=OPT_OUPUT_FILE_OR_STDOUT)
	private Path outputFile = null;
	@Parameter(names={"-f","--format"},description="output format")
	private Format format = Format.undefined;

	
	private void writeAsGraphViz(PrintWriter out,final NewickTree tree) throws XMLStreamException {
		int n=0;
		out.println("digraph G {");
		for(NewickTree.Node root:tree) {
			out.print("n"+root.getId());
			if(root.hasLabel()) {
				out.print("[label=");
				out.print(StringUtils.doubleQuote(root.getLabel().get()));
				out.print("]");
				}
			out.println(";");
			}
		
		for(NewickTree.Node root:tree) {
			if(!root.hasChildNode()) continue;
			for(NewickTree.Node c:root.getChildren()) {
				out.print("L"+n+"[shape=circle");
				if(c.hasDistance()) {
					out.print("label=\""+c.getDistance().getAsDouble()+"\"");
					}
				out.println("];");
				out.println("n"+root.getId()+" -> L"+ n+";");
				out.println("n"+c.getId() +" -> L"+ n+";");
				n++;
				}
			}
		out.println("}");
	}
	
	
	private void _writeAsJson(final JsonWriter w,final NewickTree.Node root) throws IOException {
		w.beginObject();
		if(root.hasLabel()) {
			w.name("name");
			w.value(root.getLabel().get());
			}
		if(root.hasDistance()) {
			w.name("distance");
			w.value(root.getDistance().getAsDouble());
			}
		if(root.hasChildNode()) {
			w.name("children");
			w.beginArray();
			for(NewickTree.Node c=root.getFirstChild();c!=null;c=c.getNextSibling()) {
				_writeAsJson(w,c);
				}
			w.endArray();
			}
		w.endObject();
		}

	
	private void writeAsJson(PrintWriter out,final NewickTree tree) throws IOException {
		final JsonWriter js=new JsonWriter(out);
		js.setIndent("  ");
		_writeAsJson(js,tree.getRoot());
		js.flush();
		js.close();
		}
	
	private void _writeAsXml(XMLStreamWriter w,final NewickTree.Node root) throws XMLStreamException {
		if(root.hasChildNode()) {
			w.writeStartElement("node");
			}
		else
			{
			w.writeEmptyElement("node");
			}
		if(root.hasLabel()) w.writeAttribute("name", root.getLabel().get());
		if(root.hasDistance()) w.writeAttribute("distance", String.valueOf(root.getDistance().getAsDouble()));
		
		if(root.hasChildNode()) {
			for(NewickTree.Node c=root.getFirstChild();c!=null;c=c.getNextSibling()) {
				_writeAsXml(w,c);
				}
			w.writeEndElement();
			}
		}
	
	private void writeAsXml(final PrintWriter out,final NewickTree tree) throws XMLStreamException {
		final XMLOutputFactory xof=XMLOutputFactory.newFactory();
		final XMLStreamWriter w= xof.createXMLStreamWriter(out);
		w.writeStartDocument("UTF-8", "1.0");
		_writeAsXml(w,tree.getRoot());
		w.writeEndDocument();
		w.flush();
		w.close();
		}
	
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
		  w.writeAttribute("class", "edge");
		  w.writeAttribute("mode", "static");
			  
			  w.writeEmptyElement("attribute");
				w.writeAttribute("id", "1");
				w.writeAttribute("title", "distance");
				w.writeAttribute("type", "float");
			
          w.writeEndElement();//attributes
		  
		  
		  w.writeStartElement("nodes");
		  
		  
		  for(NewickTree.Node r: tree.getAllNodes()) {
			w.writeStartElement("node");
			w.writeAttribute("id","n"+r.getId());
			if(r.hasLabel())
				{
				w.writeAttribute("label",r.getLabel().get());
				}
			else
				{
				w.writeAttribute("label","");
				}
			
			//w.writeEndElement();//attvalues
			w.writeEndElement();//node
		 	}
		  w.writeEndElement();//nodes
		
		  int n_edges=0;
		  w.writeStartElement("edges");
		  for(NewickTree.Node parent: tree.getAllNodes()) {
			if(!parent.hasChildNode()) continue;
			for(NewickTree.Node c:parent.getChildren())
				{
				w.writeStartElement("edge");
				w.writeAttribute("id","E"+n_edges);
				w.writeAttribute("type","directed");
				w.writeAttribute("source","n"+c.getId());
				w.writeAttribute("target","n"+parent.getId());
				if(c.hasDistance()) {
					w.writeAttribute("label",String.valueOf(c.getDistance().getAsDouble()));
					}
				if(c.hasDistance()) {
					w.writeStartElement("attvalues");
					w.writeEmptyElement("attvalue");
					w.writeAttribute("for", "1");
					w.writeAttribute("value",String.valueOf(c.getDistance().getAsDouble()));
					w.writeEndElement();
					}
				w.writeEndElement();
				n_edges++;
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
			
			if(format.equals(Format.undefined) && outputFile!=null ) {
				if(outputFile.toString().matches(".*\\.gexf(\\.gz)?")) {
					this.format = Format.gexf;
					}
				else if(outputFile.toString().matches(".*\\.xml(\\.gz)?")) {
					this.format = Format.xml;
					}
				else if(outputFile.toString().matches(".*\\.(dot|graphviz)(\\.gz)?")) {
					this.format = Format.graphviz;
					}
				}
			
			if(format.equals(Format.undefined) ) {
				this.format = Format.gexf;
				LOG.warn("switching fo "+this.format);
				}
			
			
			try(PrintWriter out=super.openPathOrStdoutAsPrintWriter(outputFile)) {
				switch(format) {
					case graphviz: writeAsGraphViz(out,tree);break;
					case gexf: writeAsGexf(out,tree);break;
					case xml: writeAsXml(out,tree);break;
					case json: writeAsJson(out,tree);break;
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
