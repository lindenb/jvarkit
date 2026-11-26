# NewickToGraph

![Last commit](https://img.shields.io/github/last-commit/lindenb/jvarkit.png)

convert newick to xml,graphviz,etc


## Usage


This program is now part of the main `jvarkit` tool. See [jvarkit](JvarkitCentral.md) for compiling.


```
Usage: java -jar dist/jvarkit.jar newick2graph  [options] Files

Usage: newick2graph [options] Files
  Options:
    -f, --format
      output format
      Default: undefined
      Possible Values: [undefined, gexf, xml, graphviz, json]
    -h, --help
      print help and exit
    --helpFormat
      What kind of help. One of [usage,markdown,xml].
    -o, --output
      Output file. Optional . Default: stdout
    --version
      print version and exit

```


## Keywords

 * newick



## Creation Date

20261124

## Source code 

[https://github.com/lindenb/jvarkit/tree/master/src/main/java/com/github/lindenb/jvarkit/tools/newick2graph/NewickToGraph.java](https://github.com/lindenb/jvarkit/tree/master/src/main/java/com/github/lindenb/jvarkit/tools/newick2graph/NewickToGraph.java)

### Unit Tests

[https://github.com/lindenb/jvarkit/tree/master/src/test/java/com/github/lindenb/jvarkit/tools/newick2graph/NewickToGraphTest.java](https://github.com/lindenb/jvarkit/tree/master/src/test/java/com/github/lindenb/jvarkit/tools/newick2graph/NewickToGraphTest.java)


## Contribute

- Issue Tracker: [http://github.com/lindenb/jvarkit/issues](http://github.com/lindenb/jvarkit/issues)
- Source Code: [http://github.com/lindenb/jvarkit](http://github.com/lindenb/jvarkit)

## License

The project is licensed under the MIT license.

## Citing

Should you cite **newick2graph** ? [https://github.com/mr-c/shouldacite/blob/master/should-I-cite-this-software.md](https://github.com/mr-c/shouldacite/blob/master/should-I-cite-this-software.md)

The current reference is:

[http://dx.doi.org/10.6084/m9.figshare.1425030](http://dx.doi.org/10.6084/m9.figshare.1425030)

> Lindenbaum, Pierre (2015): JVarkit: java-based utilities for Bioinformatics. figshare.
> [http://dx.doi.org/10.6084/m9.figshare.1425030](http://dx.doi.org/10.6084/m9.figshare.1425030)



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


