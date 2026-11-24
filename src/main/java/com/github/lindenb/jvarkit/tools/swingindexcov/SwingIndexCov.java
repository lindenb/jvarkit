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
package com.github.lindenb.jvarkit.tools.swingindexcov;

import java.awt.AlphaComposite;
import java.awt.BorderLayout;
import java.awt.Color;
import java.awt.Component;
import java.awt.Composite;
import java.awt.Cursor;
import java.awt.Desktop;
import java.awt.Dimension;
import java.awt.FlowLayout;
import java.awt.Graphics;
import java.awt.Graphics2D;
import java.awt.LinearGradientPaint;
import java.awt.Paint;
import java.awt.RenderingHints;
import java.awt.Toolkit;
import java.awt.event.ActionEvent;
import java.awt.event.ComponentAdapter;
import java.awt.event.KeyEvent;
import java.awt.event.MouseAdapter;
import java.awt.event.MouseEvent;
import java.awt.event.WindowAdapter;
import java.awt.geom.Ellipse2D;
import java.awt.geom.Line2D;
import java.awt.geom.Point2D;
import java.awt.geom.Rectangle2D;
import java.awt.image.BufferedImage;
import java.io.Closeable;
import java.io.File;
import java.io.IOException;
import java.net.URI;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.BitSet;
import java.util.Collections;
import java.util.HashMap;
import java.util.Iterator;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Optional;
import java.util.Random;
import java.util.Set;
import java.util.Vector;
import java.util.stream.Collectors;
import java.util.stream.DoubleStream;
import java.util.stream.IntStream;

import javax.imageio.ImageIO;
import javax.swing.AbstractAction;
import javax.swing.Action;
import javax.swing.BorderFactory;
import javax.swing.DefaultListCellRenderer;
import javax.swing.JButton;
import javax.swing.JCheckBox;
import javax.swing.JCheckBoxMenuItem;
import javax.swing.JComboBox;
import javax.swing.JComponent;
import javax.swing.JFileChooser;
import javax.swing.JFrame;
import javax.swing.JLabel;
import javax.swing.JList;
import javax.swing.JMenu;
import javax.swing.JMenuBar;
import javax.swing.JMenuItem;
import javax.swing.JOptionPane;
import javax.swing.JPanel;
import javax.swing.JScrollPane;
import javax.swing.JSeparator;
import javax.swing.JTabbedPane;
import javax.swing.JTable;
import javax.swing.JTextField;
import javax.swing.KeyStroke;
import javax.swing.ListSelectionModel;
import javax.swing.SwingUtilities;
import javax.swing.filechooser.FileFilter;

import org.apache.commons.jexl2.JexlContext;
import org.apache.commons.jexl2.Script;
import org.apache.commons.math3.stat.descriptive.moment.StandardDeviation;
import org.apache.commons.math3.stat.descriptive.rank.Median;

import com.beust.jcommander.Parameter;
import com.github.lindenb.jvarkit.bed.BedLineReader;
import com.github.lindenb.jvarkit.bio.SequenceDictionaryUtils;
import com.github.lindenb.jvarkit.gff3.SwingGff3TableModel;
import com.github.lindenb.jvarkit.hershey.Hershey;
import com.github.lindenb.jvarkit.jcommander.Launcher;
import com.github.lindenb.jvarkit.jcommander.Program;
import com.github.lindenb.jvarkit.jexl.BaseJexlHandler;
import com.github.lindenb.jvarkit.lang.CharSplitter;
import com.github.lindenb.jvarkit.lang.SmartComparator;
import com.github.lindenb.jvarkit.lang.StringUtils;
import com.github.lindenb.jvarkit.locatable.SimpleInterval;
import com.github.lindenb.jvarkit.log.Logger;
import com.github.lindenb.jvarkit.net.UrlSupplier;
import com.github.lindenb.jvarkit.samtools.reference.SwingSequenceDictionaryTableModel;
import com.github.lindenb.jvarkit.samtools.util.IntervalParser;
import com.github.lindenb.jvarkit.samtools.util.LocatableUtils;
import com.github.lindenb.jvarkit.swing.AbstractGenericTableModel;
import com.github.lindenb.jvarkit.swing.PreferredDirectory;
import com.github.lindenb.jvarkit.swing.ThrowablePane;
import com.github.lindenb.jvarkit.tabix.TabixFileReader;
import com.github.lindenb.jvarkit.tools.structvar.indexcov.IndexCovUtils;
import com.github.lindenb.jvarkit.util.bio.fasta.ContigNameConverter;
import com.github.lindenb.jvarkit.util.swing.ColorUtils;

import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.util.AbstractIterator;
import htsjdk.samtools.util.IOUtil;
import htsjdk.samtools.util.Interval;
import htsjdk.samtools.util.IntervalTreeMap;
import htsjdk.samtools.util.Locatable;
import htsjdk.samtools.util.RuntimeIOException;
import htsjdk.samtools.util.StringUtil;
import htsjdk.tribble.gff.Gff3Codec;
import htsjdk.tribble.gff.Gff3Feature;
import htsjdk.tribble.readers.LineIterator;
import htsjdk.tribble.readers.LineIteratorImpl;
import htsjdk.tribble.readers.TabixIteratorLineReader;
import htsjdk.tribble.readers.TabixReader;
import htsjdk.variant.variantcontext.VariantContextUtils;
/**
BEGIN_DOC

## Examples:

```
java -jar dist/swingindexcov.jar indexcov.bed.gz
```
or 
```
java -jar dist/swingindexcov.jar -R reference.fa indexcov.bed.gz --gff indexed.gff3.gz --helper "/TMP/myhelper.jar MyHelper"
```


## Helper

helper is based on jexl, it is used to colorize the peaks

the following JEX scrip show dot for the samples below

```jexl
var cases = ["SAMPLE1","SAMPLE2","SAMPLE3"];

for(var c:calls) {
        var is_case= cases.indexOf(c.getSample())!=-1;
        var is_var = c.isVariant();
        if(is_case && !is_var) return false;
        if(!is_case && is_var) return false;
        }

return true;
```

END_DOC
*/

@Program(
		name="swingindexcov",
		description="indexcov visualization",
		keywords={"cnv","duplication","deletion","sv"},
		creationDate="2020511",
		modificationDate="20261123",
		jvarkit_amalgamion = true,
		menu="CNV/SV"
		)
public class SwingIndexCov extends Launcher {
	private static final Logger LOG = Logger.of(SwingIndexCov.class);
	private static final int MAX_GFF3_ROWS = 10_000;
	@Parameter(names={"-R","--reference"},description=DICTIONARY_SOURCE)
	private Path dictSource = null;
	@Parameter(names={"--gff","--gff3"},description="GFF3 file indexed with tabix to plot the genes.")
	private String gff3Path = null;
	@Parameter(names={"--roi","--bed"},description="BED file with regions of interest, to plot")
	private Path roiBedPath = null;
	@Parameter(names={"--jexl"},description="JEXL code for highlighting. "+BaseJexlHandler.OPT_WHAT_IS_JEXL)
	private Path jexlCode = null;
	@Parameter(names={"--n-random"},description="When looking at a specific sample, choose 'x' random sample to display alongside. <0 to disable.")
	private int choose_n_random_samples_for_observed = 10;
	
	/** describe a row in indexcov */
	private static class Row implements Locatable {
		private final String[] tokens;
		private final BitSet converted;
		private final float[] values;
		private Double median=null;
		private Double stddev=null;
		Row(final String[] tokens) {
			this.tokens= tokens;
			this.converted = new BitSet(tokens.length);
			this.values = new float[tokens.length];
			}
		public DoubleStream stream() {
			return IntStream.range(3, size()).mapToDouble(IDX->raw(IDX));
			}
		
		public double getStdDev() {
			if(this.stddev==null) {
				this.stddev =  new StandardDeviation().evaluate(stream().toArray());
				}
			return this.stddev;
			}
		
		public double getMedian() {
			if(this.median==null) {
				this.median = new Median().evaluate(stream().toArray());
				}
			return this.median;
			}
		
		public float raw(int col) {
			if(col<3) throw new IndexOutOfBoundsException("bad index ("+col+"<3)");
			if(col>=size()) throw new IndexOutOfBoundsException("bad index ("+col+">="+size()+")");
			if(!this.converted.get(col)) {
				values[col]=Float.parseFloat(tokens[col]);
				this.converted.set(col);
				}
			return values[col];
			}
		public int getNSamples() {
			return size()-3;
			}
		public int size() {
			return tokens.length;
			}
		@Override
		public String getContig() {
			return tokens[0];
			}
		@Override
		public int getStart() {
			return 1 + Integer.parseInt(tokens[1]);
			}
		@Override
		public int getEnd() {
			return Integer.parseInt(tokens[2]);
			}
		
		/*
		private void norm() {
			final double[] v= new double[getNSamples()];
			for(int i=3;i<size();i++) {
				v[i-3]=get(i);
				}
			final double med = getMedian();
			if(med==0) {
				Arrays.fill(v,0.0);
				}
			else
				{
				for(int i=0;i< v.length;++i) {
					v[i]=v[i]/med;
					}
				}
			for(int i=0;i< v.length;++i) {
				this.values[i+3]=(float)v[i];
				}
			}*/
		
		@Override
		public String toString() {
		        return LocatableUtils.toNiceString(this);
		        }
		}
	
	/** Scan lines of a tabix file */
	private static class TabixScanner extends AbstractIterator<Row> implements Closeable {
		private final TabixFileReader tfr;
		private final Iterator<String> iter;
		private List<Row> buffer=new ArrayList<>();
		TabixScanner(final String tabixUri,final Locatable interval) throws IOException {
			 this.tfr = new TabixFileReader(tabixUri);
			 this.iter = this.tfr.iterator(interval.getContig(), interval.getStart(),interval.getEnd());
			}
		/* get row ahead of the current one */
		private Row at(final int i) {
			// fill the buffer
			while(i >= buffer.size() && this.iter.hasNext()) {
					final String line = iter.next();
					if(line==null) break;
					if(line.startsWith("#")) continue;
					final String[] tokens = CharSplitter.TAB.split(line);
					final Row row = new Row(tokens);
					this.buffer.add(row);
				}
			return i>=buffer.size()?null:buffer.get(i);
			}
		
		@Override
		protected Row advance() {
			final Row r = at(0);
			if(r==null) return null;
			this.buffer.remove(0);
			return r;
			}
		
		@Override
		public void close()  {
			 this.tfr.close();
			}
		}
	
	
	public static abstract class Helper {
		public abstract void initialize(final String[] header);
		public String getDisplayName(final String sn) {
			return sn;
			}
		public Color getColorForSample(final String srcName) {
			return Color.BLACK;
			}
		public Optional<Color> getColor(int[] indexes,float[] values) {
			return Optional.empty();
			}
		public void dispose() {
			}
		protected Color getDefaultColorForSample(final int index, final int n_samples) {
			if(index<3) throw new IllegalArgumentException();
			return  Color.getHSBColor((float) (index-3) / (float)n_samples, 0.85f, 1.0f);
			}
		}
	
	
	
	public static class DefaultHelper extends Helper {
		private final Map<String, Integer> sample2tsv_index=new HashMap<>();
		protected final IndexCovUtils indexCovUtils = new IndexCovUtils(IndexCovUtils.DEFAULT_TRESHOLD);
		private List<String> samples = Collections.emptyList();
		@Override
		public void initialize(final String[] header) {
			this.samples = Arrays.asList(header);
			for(int i=3;i<header.length;i++) {
				this.sample2tsv_index.put(header[i], i);
				}
			}
		protected String getSampleByTsvColumn(int index_in_tsv) {
			if(index_in_tsv<3) throw new IllegalArgumentException("expected tsv index >=3 got "+index_in_tsv);
			if((index_in_tsv)>=samples.size()) throw new IllegalArgumentException("expected index_in_tsv:"+index_in_tsv+" < "+samples.size());
			return this.samples.get(index_in_tsv);
			}
		
		protected int getNSamples() {
			return sample2tsv_index.size();
			}
		@Override
		public String getDisplayName(final String sn) {
			return sn;
			}
		@Override
		public Color getColorForSample(final String srcName) {
			final Integer  i= sample2tsv_index.getOrDefault(srcName,null);
			if(i==null) throw new IllegalStateException("srcName:"+srcName);
			return getDefaultColorForSample(i.intValue(),getNSamples());
			}
		@Override
		public Optional<Color> getColor(int[] indexes,float[] values) {
			if(indexes.length<=1) return Optional.empty();
			if(indexes.length!=values.length) throw new IllegalArgumentException("indexes.size!=values.size");
			
			
			int nHetDel=0;
			int nHomDel=0;
			int nHetDup=0;
			int nHomDup=0;
			@SuppressWarnings("unused")
			int nOther=0;

			
			for(float value: values) {
				if(indexCovUtils.isHomDel(value)) {
					nHomDel++;
					}
				else if(indexCovUtils.isHetDel(value)) {
					nHetDel++;
					}
				else if(indexCovUtils.isHetDup(value)) {
					nHetDup++;
					}
				else if(indexCovUtils.isHomDup(value)) {
					nHomDup++;
					}
				else {
					nOther++;
					}
				}
			if(nHetDel==1 && nHomDel==0 && nHetDup==0 && nHomDup==0) {
				return Optional.of(Color.CYAN);
				}
			else if(nHetDel==0 && nHomDel==0 && nHetDup==1 && nHomDup==0) {
				return Optional.of(Color.ORANGE);
				}
			return Optional.empty();
			}
		@Override
		public void dispose() {
			}
		}
	
	
	
	public interface JexlCall {
		public int getIndexInTsv();
		public String getSample();
		public float getValue();
		public boolean isHomDel();
		public boolean isHetDel();
		public boolean isHetDup();
		public boolean isHomDup();
		public default boolean isDel() { return isHomDel() || isHetDel();}
		public default boolean isDup() { return isHetDup() || isHomDup();}
		public default boolean isVariant() { return isDel() || isDup();}
		}
	
	public class JexlHelper extends DefaultHelper {
	private final ColorUtils colorUtils=new ColorUtils();
	private final IndexCovJexlHandler handler;
	
	private class IndexCovJexlContext implements JexlContext {
		private final List<JexlCall> calls;
		private final Map<String,JexlCall> sample2call;
		public IndexCovJexlContext(final int[] indexes,final float[] values) {
			
			if(indexes.length!=values.length) throw new IllegalArgumentException("indexes.size!=values.size");
			this.calls = new ArrayList<>(indexes.length);
			this.sample2call = new HashMap<>(indexes.length);
			for(int i=0;i< indexes.length;++i) {
				final JexlCall c=new JexlCallImpl(indexes[i],values[i]);
				calls.add(c);
				sample2call.put(c.getSample(), c);
				}}
		 @Override
	        public Object get(final String name) {
	            if(name.equals("calls")) return this.calls;
	            if(name.equals("sample2call")) return this.sample2call;
	            return false;
	            }
	        @Override
	        public boolean has(final String key) {
	            if(key.equals("calls")) return true;
	            if(key.equals("sample2call")) return true;
	            return false;
	            }
	        @Override
	        public void set(final String key, Object arg1) {
	            throw new UnsupportedOperationException();
	            }
		}
	
	private class IndexCovJexlHandler  {
		private final Script jexlScript;
		public IndexCovJexlHandler(final String expr) {
			this.jexlScript =  VariantContextUtils.engine.get().createScript(expr);
			}
		
		public Optional<Color> toColor(final IndexCovJexlContext ctx) {
			final Object o = this.jexlScript.execute(ctx);
			if(o==null || o.equals(Boolean.FALSE)) return Optional.empty();
			if(o.equals(Boolean.TRUE)) return Optional.of(Color.BLACK);
			if(o instanceof Color) return Optional.of(Color.class.cast(o));
			
			final String s= String.valueOf(o);
			if(s.equals("null") || s.equals("0") ) return Optional.empty();
			if(s.equals("1") ) return Optional.of(Color.BLACK);
			try {
				return Optional.ofNullable(colorUtils.parse(s));
				}
			catch(final Throwable err) {
				System.err.println("Color error "+err.getMessage());
				return Optional.empty();
				}
			}
		}
	
	private class JexlCallImpl implements JexlCall {
		final int index_in_tsv;
		final float value;
		JexlCallImpl(int index_in_tsv,float value) {
			if(index_in_tsv<3) throw new IllegalArgumentException("got index_in_tsv<3 :"+index_in_tsv);
			this.index_in_tsv = index_in_tsv;
			this.value=value;
			}
		@Override
		public String getSample() {
			return JexlHelper.this.getSampleByTsvColumn(getIndexInTsv());
			}
		@Override
		public int getIndexInTsv() {
			return this.index_in_tsv;
			}
		@Override
		public float getValue() {
			return value;
			}
		public boolean isHomDel() { return indexCovUtils.isHomDel(getValue()); }
		public boolean isHetDel() { return indexCovUtils.isHetDel(getValue()); }
		public boolean isHetDup() { return indexCovUtils.isHetDup(getValue()); }
		public boolean isHomDup() { return indexCovUtils.isHomDup(getValue()); }
		}
	private JexlHelper(final Path scriptPath) throws IOException {
			IOUtil.assertFileIsReadable(scriptPath);
			this.handler = new IndexCovJexlHandler( Files.readString(scriptPath));
			}
	
	
	@Override
		public Optional<Color> getColor(final int[] indexes_in_tsv,final float[] values) {
			if(indexes_in_tsv.length<=1) return Optional.empty();
			final IndexCovJexlContext context = new IndexCovJexlContext(indexes_in_tsv,values);
			return this.handler.toColor(context);
			}
	}
	
	@SuppressWarnings("serial")
	private static class XFrame extends JFrame {
		private final List<Locatable> history = new ArrayList<>();
		private int index_in_history = -1;
		/** original srcDict */
		private final SAMSequenceDictionary srcDict;
		private final String tabixFileUri;
		private final JList<Sample> jlistSamples;
		private final JComboBox<String> jcomboxChromosomes;
		private final JPanel drawingArea;
		private BufferedImage offscreen = null;
		private Plotter currentThread = null;
		private final JTextField jtextFieldLocation;
		private final JCheckBox jcboxPerSample;
		private final JCheckBox jcboxShowName;
		private final JMenu jmenuHyperlinks;
		private final String gff3Path;
		private final Helper helper;
		private final SwingGff3TableModel gff3TableModel;
		private final IntervalTreeMap<Interval> roiTreeMap = new IntervalTreeMap<Interval>();// genes of interest
		private final AbstractGenericTableModel<Interval> roiTableModel;
		private Sample observed_sample = null;
		private final JMenu jmenu_observed_sample;
		private final int choose_n_random_samples_for_observed;
		private final JCheckBoxMenuItem cboxSmooth;
		private final JCheckBoxMenuItem cboxHideLengthIsNot16384;
		private final JCheckBoxMenuItem cboxHorizontalMedianNorm;
		private final JCheckBoxMenuItem cboxHideHighStdDev;
		private static class Sample {
			private final String _srcName;
			final String displayName;
			private final int column_in_tsv;//first sample has index 3
			Color color;
			Sample(final String srcName,final String displayName,int column_in_tsv) {
				if(column_in_tsv<3) throw new IllegalArgumentException();
				this._srcName= srcName;
				this.displayName= displayName;
				this.column_in_tsv = column_in_tsv;
				this.color= Color.LIGHT_GRAY;
				}
			/** original name in tsv */
			public String getSrcName() {
				return this._srcName;
				}
			public String getDisplayName() {
				return this.displayName;
				}
			/** index in TSV, must be >=3 */
			public int getTsvColumn() {
				return this.column_in_tsv;
				}
			@Override
			public int hashCode() {
				return Integer.hashCode(column_in_tsv);
				}
			@Override
			public boolean equals(Object obj) {
				if(obj==this) return true;
				if(obj==null || !(obj instanceof Sample)) return false; 
				return column_in_tsv==Sample.class.cast(obj).column_in_tsv;
				}
			@Override
			public String toString() {
				return this.getDisplayName();
				}
			}
		
		private abstract class ChangeViewAction extends AbstractAction {
			final double factor;
			ChangeViewAction(String title,double factor) {
				super(title);
				this.factor=factor;
				}
			@Override
			public Object getValue(String key)
				{
				if(key.equals(AbstractAction.SHORT_DESCRIPTION)) return getShortDesc();
				return super.getValue(key);
				}
			@Override
			public void actionPerformed(final ActionEvent e)
				{
				final Optional<SimpleInterval> optR = getUserInterval();
				if(!optR.isPresent()) return;
				Locatable r= optR.get();
				final SAMSequenceRecord ssr=srcDict.getSequence(r.getContig());
				if(ssr==null) return;
				r= change(ssr,r);
				if(r==null) return;
				jtextFieldLocation.setText(r.getContig()+":"+r.getStart()+"-"+r.getEnd());
				XFrame.this.offscreen=null;
				pushHistory();
				updateHyperlinks();
				updateGff3Table();
				updateROITable();
				drawingArea.repaint();
				}
			abstract Locatable change(SAMSequenceRecord ssr,Locatable loc);
			abstract String getShortDesc();
			@Override
			public String toString()
				{
				return String.valueOf(getValue(AbstractAction.NAME));
				}
			}
		
		
		private class ZoomAction extends ChangeViewAction {
			ZoomAction(double factor) {
				super("x"+factor,factor);
				}
			@Override
			Locatable change(final SAMSequenceRecord ssr, Locatable r)
				{
				final double L= Math.max(15_000/2.0,r.getLengthOnReference()/2.0*factor);
				final double mid = r.getStart()+r.getLengthOnReference()/2;
				int x1= (int)Math.max(1,mid-L);
				int x2= (int)Math.min(mid+L,ssr.getLengthOnReference());
				return new SimpleInterval(r.getContig(),x1,x2);
				}
			@Override
			String getShortDesc()
				{
				return "Scale by "+factor;
				}
			}
		
		private class ShiftAction extends ChangeViewAction {
			ShiftAction(String title,double factor) {
				super(title,factor);
				}
			@Override
			Locatable change(final SAMSequenceRecord ssr, final Locatable r)
				{
				final double L= r.getLengthOnReference()*Math.abs(factor);
				int x1,x2;
				if(factor<0) {
					x1 = Math.max(1,r.getStart() - (int)L);
					x2 = Math.min(ssr.getLengthOnReference(),x1 + r.getLengthOnReference());
					}
				else
					{
					x2 = Math.min(ssr.getLengthOnReference(),r.getEnd() + (int)L);
					x1 = Math.max(1,x2 -r.getLengthOnReference());
					}
				return new SimpleInterval(r.getContig(),x1,x2);
				}
			@Override
			String getShortDesc()
				{
				return "Shift by "+factor;
				}
			}
		
		private static class BestPoint {
			Sample sample;
			double x;
			double y;
			float v;
		}
		
		private class Plotter extends Thread {
			int width;
			int height;
			String tabixUri;
			List<Sample> samples;
			Locatable interval;
			boolean per_sample=false;
			transient boolean abort_flag=false;
			final double min_cov = 0.0;
			final double max_cov = 2.5;
			final int top_margin=30;
			String gff3Path = null;
			final Hershey _hershey = new Hershey();
			Helper helper = null;
			boolean showNames = false;
			IntervalTreeMap<Interval> roiTreeMap = null;
			Sample the_observed_sample;
			boolean smooth = false;
			final int smooth_size=4;
			boolean ignore_length_is_not_16384=false;
			boolean skip_high_stddev =false;
			boolean apply_horizonal_median_norm =false;

			
			private void updateDrawingArea(final BufferedImage img) {
				if(this.abort_flag) return;
				SwingUtilities.invokeLater(()->{
					offscreen = img;
					drawingArea.repaint();
				});
			}
			
			
			private double pos2pixel(int pos) {
				return ((pos-(double)this.interval.getStart())/this.interval.getLengthOnReference())*this.width;
				}
			
			private void plotROI(final Graphics2D g,final BufferedImage img) {
				if(this.roiTreeMap.isEmpty()) return;
				//if(this.interval.getLengthOnReference() > 300_000_000) return;
				g.setColor(Color.GRAY);
				final Composite oldc = g.getComposite();
				g.setComposite(AlphaComposite.getInstance(AlphaComposite.SRC_OVER,0.2f));
				for(Interval roi:this.roiTreeMap.getOverlapping(this.interval)) {
					final double x0 = pos2pixel(roi.getStart());
					final double x1 = pos2pixel(roi.getEnd());
					g.fill(new Rectangle2D.Double(x0,0,Math.max(1.0,x1-x0),this.height/6.0));
					}
				g.setComposite(oldc);
				}
			
			private void plotGenes(final Graphics2D g,final BufferedImage img) {
					if(this.gff3Path==null || this.interval==null) return;
					final double midy= 20;
					long now = System.currentTimeMillis();
					g.setColor(Color.MAGENTA);
					try (TabixReader tbr = new TabixReader(this.gff3Path)) {						
						final Gff3Codec codec = new Gff3Codec(Gff3Codec.DecodeDepth.SHALLOW);
						final TabixReader.Iterator iter0=tbr.query(interval.getContig(),interval.getStart(),interval.getEnd());
						final LineIterator lr = new LineIteratorImpl( new TabixIteratorLineReader(iter0));
						while(!codec.isDone(lr) && !this.abort_flag) {
								final Gff3Feature gffline = codec.decode(lr);
								if(gffline==null) continue;
								final double h;
								if(	gffline.getType().equals("gene") ||
									gffline.getType().equals("transcript") ||
									gffline.getType().equals("processed_transcript"))
									{
									h=1;
									}
								else if(gffline.getType().equals("exon")) {
									h=3;
									}
								else {
									continue;
									}
								double x0 = pos2pixel(gffline.getStart());
								double x1 = pos2pixel(gffline.getEnd());
								g.fill(new Rectangle2D.Double(x0,midy-h/2.0,(x1-x0),h));
								if(System.currentTimeMillis()-now>1000L) {
									updateDrawingArea(img);
									now = System.currentTimeMillis();
									}
								}
						codec.close(lr);
						}
					catch(Throwable err) {
						
						}
					}
			
			private void drawText(final Graphics2D g,double x,double y,String title,double fontHeight,int side) {
				final double textWidth = title.length()*fontHeight;
				double dx =0;
				if(side==0) dx = -textWidth/2.0;
				this._hershey.paint(g, title, x +dx ,y,textWidth,fontHeight);
				}
			
			private float getValue(final Row row,int sample_index) {
				final float v = row.raw(sample_index);
				if(this.apply_horizonal_median_norm) {
					final double median = row.getMedian();
					if(median==0) return 0.0f;
					return (float) (v/median);
					} 
				else
					{
					return v;
					}
				}
			
			@Override
			public void run() {
				final Map<String,BestPoint> sample2best = new HashMap<>();
				final BufferedImage img = new BufferedImage(this.width,this.height, BufferedImage.TYPE_INT_RGB);
				final Graphics2D g = img.createGraphics();
				g.setColor(Color.WHITE);
				g.setRenderingHint(RenderingHints.KEY_RENDERING, RenderingHints.VALUE_RENDER_QUALITY);
				g.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
				g.fillRect(0, 0, this.width, this.height);
				plotROI(g,img);
				final double sample_height =
						this.per_sample?
						(this.height-top_margin)/(double)samples.size():
						(this.height-top_margin);
				if(this.samples.isEmpty() || this.interval==null || this.width<=0 || sample_height<=1) {
					if(sample_height<=1) {
						g.setColor(Color.BLACK);
						drawText(g,0,10,"Too many samples N="+this.samples.size()+" height:"+sample_height,12,-1);
						}
					updateDrawingArea(img);
					return;
					}
				
				final String title = new SimpleInterval(this.interval).toNiceString()+" length: "+ StringUtils.niceInt(this.interval.getLengthOnReference())+" bp";
				g.setColor(Color.BLACK);
				drawText(g,0,0, title,14,-1);
				double prev_x=0;
				double[] prev_y=null;
				long now = System.currentTimeMillis();
				
				
				if(this.per_sample) {
					final double fontSize=Math.min(12,sample_height/10.0);
					for(int i=0;i< this.samples.size() && !abort_flag;i++) {
						g.setColor(samples.get(i).color);
						drawText(g,1,top_margin + sample_height*i+1.0, samples.get(i).getDisplayName(),fontSize,-1);
						g.setColor(new Color(240,240,240));
						for(double z=0.0;z<=2.0;z+=0.5) {
							final double y = top_margin + (sample_height*(i+1)) - ((z-min_cov)/(max_cov-min_cov) * sample_height);
							drawText(g,1,y,String.valueOf(z),9,-1);
							g.draw(new Line2D.Double(0,y,this.width, y));
							}
						}
					}
				else
					{
					g.setColor(Color.GRAY);
					for(double z=0.0;z<=2.0;z+=0.5) {
						final String sn = String.valueOf(z);
						final double y = this.height - ((z - min_cov)/(max_cov-min_cov)) * sample_height;
						drawText(g,0,y,sn,10,-1);
						g.draw(new Line2D.Double(0,y,this.width, y));
						}
					}
				final double MAX_STD_DEV= 0.2;
				final Median median = new Median();
				final List<Row> prev_rows= new ArrayList<>();
				try(TabixScanner iter=new TabixScanner(this.tabixUri,this.interval)) {
					while(!abort_flag && iter.hasNext()) {
						final Row row = iter.next();
						
						if(this.ignore_length_is_not_16384 && row.getLengthOnReference() != 1_6384) {
							prev_rows.clear();
							continue;
							}
						
						if(this.skip_high_stddev && row.getNSamples()>1 && row.getStdDev()>MAX_STD_DEV) {
							prev_rows.clear();
							continue;
							}
						
                        while(this.smooth && prev_rows.size()> this.smooth_size) {
                                prev_rows.remove(0);
                               }
                    
						/*if(this.smooth && row.getNSamples()>100) {
							final long n1= row.stream().filter(V-> V>1.5).count() ;
							final long n2= row.stream().filter(V-> V<0.5).count() ;
							if(n1 > (row.getNSamples()/10.0) ||
								n2 > (row.getNSamples()/10.0) ||
							   (n1+n2) > (row.getNSamples()/10.0)
									) 
									{
									prev_rows.clear();
									continue;
									}
							}*/
						
						//previous rows on same contig ?
						if(this.smooth && !prev_rows.isEmpty() && !prev_rows.get(0).contigsMatch(row)) {
							prev_rows.clear();
							}
						

						
						final double x0 = pos2pixel(row.getStart());
						final double x1 = pos2pixel(row.getEnd());
						final double[] array_y = new double[samples.size()];;

						//special point ?
						
						/** values in tsv table */
						final float[] all_tsv_values = new float[this.samples.size()];
						/** indexes in tsv table */
						final int[] all_tsv_indexes = new int[this.samples.size()];
						
						for(int i=0;i< samples.size() && !abort_flag;i++) {
							final Sample sn = samples.get(i);
							final int sample_column = sn.getTsvColumn();
							final float value;
							if(this.smooth) {
								final List<Float> mean= new ArrayList<>(this.smooth_size*2+1);
								for(int x=0;x< prev_rows.size();++x) {
									mean.add(getValue(prev_rows.get(x),sample_column));
									}
								mean.add( getValue(row,sample_column));
								for(int look_ahead =0; look_ahead< this.smooth_size;++look_ahead) {
									final Row next_row = iter.at(look_ahead);
									if(next_row==null) break;
									if(!next_row.contigsMatch(row)) break;
									mean.add(getValue(next_row,sample_column));

									}
								value = (float)median.evaluate(mean.stream().mapToDouble(V->V.doubleValue()).toArray());
								}
							else
								{
								value = getValue(row, sample_column);
								}
							all_tsv_values[i] = value;
							all_tsv_indexes[i] = sample_column;
							if(all_tsv_indexes[i]<3) throw new IllegalArgumentException("bad index "+all_tsv_indexes[i]);
							
							
							final Color sample_color ;
							if(this.the_observed_sample ==null) {
								sample_color=samples.get(i).color;
								}
							else if(sn.equals(this.the_observed_sample)) {
								sample_color = Color.RED;
								}
							else
								{
								//something blue
								sample_color =  Color.getHSBColor(0.5f+0.1f*((float) i / (float)samples.size()), 0.85f, 1.0f);
								}
							
							final double frac = (value - min_cov)/(max_cov-min_cov);
							final double y;

							final float ALPHA = 0.8f;
							final Composite oldcomposite = g.getComposite();
							g.setComposite(AlphaComposite.getInstance(AlphaComposite.SRC_OVER,ALPHA));

							if(this.per_sample) {
								final double bottom_y = top_margin + (sample_height*(i+1));
								final double mid_y = bottom_y - (1.0/(max_cov-min_cov))*sample_height;
								
								y= bottom_y - frac*sample_height;
								final Rectangle2D rec;
								final Paint oldPaint = g.getPaint();
								final LinearGradientPaint grad;
								if(value>=1.0)
									{
									final Color[] p_colors = {Color.LIGHT_GRAY,Color.CYAN,Color.BLUE};
							     	final float[] p_dist = {
								     		(float)((1.0-1.0)/(max_cov-1.0)),
								     		(float)((1.5-1.0)/(max_cov-1.0)),
								     		(float)((2.0-1.0)/(max_cov-1.0))
								     		};
									final double top_y = top_margin + (sample_height*(i));
									final Point2D p_start = new Point2D.Double(0,mid_y);
	 								final Point2D p_end = new Point2D.Double(0,top_y);
	 								grad = new LinearGradientPaint(p_start,p_end, p_dist, p_colors);
	 								rec = new Rectangle2D.Double(x0,y,(x1-x0),mid_y-y);
	 								
									}
								else
									{
									final Color[] p_colors = {Color.LIGHT_GRAY,Color.ORANGE, Color.RED};
									final float[] p_dist = { 0.0f,0.5f,1f};
								    
									final Point2D p_start = new Point2D.Double(0,mid_y);
	 								final Point2D p_end = new Point2D.Double(0,bottom_y);
							     	
						     		grad = new LinearGradientPaint(p_start,p_end, p_dist, p_colors);
									rec = new Rectangle2D.Double(x0,mid_y, (x1-x0),y-mid_y);
									}
								g.setPaint(grad);
								g.fill(rec);
								g.setPaint(oldPaint);
								if(x1-x0>3) {
									g.setColor(sample_color);
									g.draw(rec);
									}
								}
							else
								{
								boolean use_elipse=false;
								g.setColor(sample_color);
								y = this.height - ((value - min_cov)/(max_cov-min_cov)) * sample_height;
								if((x1-x0 > 2) || !use_elipse) {
									if(prev_y!=null) {
										g.draw(new Line2D.Double(prev_x, prev_y[i], prev_x, y));
										}
									g.draw(new Line2D.Double(x0, y, x1, y));
									}
								else
									{
									//final double radius=(x1-x0);
									final double radius=2;
									g.fill(new Ellipse2D.Double(x0-radius, y-radius, radius*2, radius*2));
									}
								array_y[i] = y;
								if(this.showNames && (value < 0.6 || value > 1.4)) {
									BestPoint best = sample2best.get(sn.getSrcName());
									if(best==null || Math.abs(best.v) <  Math.abs(value)) {
										if(best==null) {
											best = new BestPoint();
											best.sample = sn;
											sample2best.put(sn.getSrcName(),best);
											}
										best.x = (x0+x1)/2.0;
										best.y = y;
										best.v = value;
										}
									}
								}
							g.setComposite(oldcomposite);
							}
						
						if(!abort_flag) {
							/* interesting points at top */
							final Optional<Color> interesting = this.helper.getColor(all_tsv_indexes, all_tsv_values);
							if(interesting.isPresent()) {
								final double mid = (x0+x1)/2.0;
								final double y2 = this.top_margin/2.0;
								g.setColor(interesting.get());
								g.fill(new Ellipse2D.Double(mid-2.5,y2-2.5,5,5));
								}
							}
						
						
						if(System.currentTimeMillis()-now>1000L) {
							updateDrawingArea(img);
							now = System.currentTimeMillis();
							}
						prev_x= x1;
						prev_y = array_y;
						
						if(this.smooth) {
							prev_rows.add(row);
							while(prev_rows.size()> this.smooth_size) {
								prev_rows.remove(0);
								}
							}
						}
					//plot names
					for(String sn:sample2best.keySet()) {
						final BestPoint best = sample2best.get(sn);
						g.setColor(best.sample.color);
						drawText(g, best.x, best.y+2, best.sample.getDisplayName(), 13, 0);
						if(abort_flag) break;
						}
					plotGenes(g,img);
					}
				catch(final IOException err) {
					err.printStackTrace();
					}
				updateDrawingArea(img);
			}
		}
		
		
		
		XFrame(final SAMSequenceDictionary srcDict,
				final String tabixFileUri,
				final String gff3path,
				final Path roiBedPath,
				final Helper helper,
				final int choose_n_random_samples_for_observed
				) throws IOException {
			super(SwingIndexCov.class.getSimpleName());
			super.setDefaultCloseOperation(JFrame.DISPOSE_ON_CLOSE);
			this.tabixFileUri = tabixFileUri;
			this.gff3Path = gff3path;
			this.helper = helper;
			this.choose_n_random_samples_for_observed=choose_n_random_samples_for_observed;
			final JMenuBar menuBar = new JMenuBar();
			setJMenuBar(menuBar);
			JMenu menu=new JMenu("File");
			menuBar.add(menu);
			menu.add(new JMenuItem(new AbstractAction("About...") {
				@Override
				public void actionPerformed(ActionEvent arg0) {
					JOptionPane.showMessageDialog(XFrame.this, SwingIndexCov.class.getSimpleName()+". Author : Pierre Lindenbaum PhD.");
					}
				}));
			menu.add(new JMenuItem(new AbstractAction("Save As...") {
				@Override
				public void actionPerformed(final ActionEvent arg0) {
					doMenuSaveAs();
					}
				}));
			menu.add(new JSeparator());
			menu.add(new JMenuItem(new AbstractAction("Quit") {
				@Override
				public void actionPerformed(ActionEvent arg0) {
					XFrame.this.setVisible(false);
					XFrame.this.dispose();
					}
				}));
			menuBar.add(this.jmenuHyperlinks = new JMenu("Hyperlinks"));
			
			/* begin stuff for "observed sample" */
			if(choose_n_random_samples_for_observed>=0) {
				menu = new JMenu("One Sample");
				this.jmenu_observed_sample = menu;
				menuBar.add(menu);
				AbstractAction action = new AbstractAction("Select All") {
					@Override
					public void actionPerformed(ActionEvent e) {
						jlistSamples.getSelectionModel().clearSelection();
						updateObservedSample(null);
						}
					};
				action.putValue( Action.SHORT_DESCRIPTION, "Select all" );
				action.putValue( Action.MNEMONIC_KEY, KeyEvent.VK_A );
				action.putValue( Action.ACCELERATOR_KEY, KeyStroke.getKeyStroke(KeyEvent.VK_A, KeyEvent.CTRL_DOWN_MASK )  );
				menu.add(new JMenuItem(action));

				
				action = new AbstractAction("Find Sample...") {
					@Override
					public void actionPerformed(ActionEvent e) {
						String sample_name=JOptionPane.showInputDialog(XFrame.this.drawingArea, "select sample...",observed_sample==null?"":observed_sample.getDisplayName());
						if(StringUtils.isBlank(sample_name))return;
						sample_name= sample_name.toLowerCase();
						Sample sel_sample =null;
						int start=-1;
						for(int i=0;i<  jlistSamples.getModel().getSize() && observed_sample!=null;i++) {
							if(jlistSamples.getModel().getElementAt(i).equals(observed_sample)) {
								start=i;
								break;
								}
							}
						
						for(int i=start+1;i<  jlistSamples.getModel().getSize();i++) {
							final Sample sn = jlistSamples.getModel().getElementAt(i);
							if(sn.getDisplayName().toLowerCase().contains(sample_name)) {
								sel_sample=sn;
								break;
								}
							}
						if(sel_sample==null && start>=0) {
							for(int i=0; i<=start && i<  jlistSamples.getModel().getSize();i++) {
								final Sample sn = jlistSamples.getModel().getElementAt(i);
								if(sn.getDisplayName().toLowerCase().contains(sample_name)) {
									sel_sample = sn;
									break;
									}
								}
							}
						if(sel_sample==null) {
							JOptionPane.showMessageDialog(
									XFrame.this.drawingArea,
									"Cannot find "+sample_name,
									"Not found",
									JOptionPane.WARNING_MESSAGE,
									null
									);
							}
						else
							{
							updateObservedSample(sel_sample);
							}
						}
					};
				action.putValue( Action.SHORT_DESCRIPTION, "Find Sample by name." );
				action.putValue( Action.MNEMONIC_KEY, KeyEvent.VK_F );
				action.putValue( Action.ACCELERATOR_KEY, KeyStroke.getKeyStroke(KeyEvent.VK_F, KeyEvent.CTRL_DOWN_MASK )  );
				menu.add(new JMenuItem(action));
	
				// select next observed sample
				action=new AbstractAction("Next Sample") {
					@Override
					public void actionPerformed(ActionEvent e) {
						Sample new_observed_sample;
						if(jlistSamples.getSelectionModel().isSelectionEmpty() || observed_sample==null) {
							new_observed_sample = jlistSamples.getModel().getElementAt(0);
							}
						else
							{
							//find next observed sample
							int i=0;
							for(i=0;i<  jlistSamples.getModel().getSize();i++) {
								if(jlistSamples.getModel().getElementAt(i)==observed_sample) {
									i=i+1;
									break;
									}
								}
							if(i>=jlistSamples.getModel().getSize()) {
								i=0;
								}
							if(i<jlistSamples.getModel().getSize()) {
								new_observed_sample  = jlistSamples.getModel().getElementAt(i);
								}
							else
								{
								new_observed_sample = null;
								}
							}
						updateObservedSample(new_observed_sample);
						}
					};
				action.putValue( Action.SHORT_DESCRIPTION, "Change the next 'observed' sample. Display 'n' random samples" );
				action.putValue( Action.MNEMONIC_KEY, KeyEvent.VK_N );
				action.putValue( Action.ACCELERATOR_KEY, KeyStroke.getKeyStroke(KeyEvent.VK_N, KeyEvent.CTRL_DOWN_MASK )  );
				menu.add(new JMenuItem(action));
				// select next observed sample
				action=new AbstractAction("Random for Sample") {
					@Override
					public void actionPerformed(final ActionEvent e) {
						final Sample new_observed_sample;
						if(jlistSamples.getSelectionModel().isSelectionEmpty() || observed_sample==null) {
							new_observed_sample = jlistSamples.getModel().getElementAt(0);
							}
						else
							{
							new_observed_sample = observed_sample;
							}
						updateObservedSample(new_observed_sample);
						}
					};
				action.putValue( Action.MNEMONIC_KEY, KeyEvent.VK_R );
				action.putValue( Action.ACCELERATOR_KEY, KeyStroke.getKeyStroke(KeyEvent.VK_R, KeyEvent.CTRL_DOWN_MASK )  );
				action.putValue( Action.SHORT_DESCRIPTION, "reload the 'observed' sample. Display 'n' random samples" );
				menu.add(new JMenuItem(action));
				} /* end stuff for "observed sample" */
			else
				{
				this.jmenu_observed_sample = null;
				}
			
			/* filter menu */
			{
			menu=new JMenu("Filters");
			menuBar.add(menu);
			menu.add(this.cboxSmooth=new JCheckBoxMenuItem(new AbstractAction("Smooth") {
				@Override
				public void actionPerformed(ActionEvent e) {
					offscreen=null;
					drawingArea.repaint();
					}
				}));
			menu.add(this.cboxHideLengthIsNot16384=new JCheckBoxMenuItem(new AbstractAction("Hide Length is not HideLengthIsNot16384") {
				@Override
				public void actionPerformed(ActionEvent e) {
					offscreen=null;
					drawingArea.repaint();
					}
				}));
			AbstractAction.class.cast(this.cboxHideLengthIsNot16384.getAction()).putValue( Action.SHORT_DESCRIPTION, "Ignore rows having a length on reference !=16384 which is the std length for indexcov" );
			
			menu.add(this.cboxHorizontalMedianNorm=new JCheckBoxMenuItem(new AbstractAction("Normalize on median value") {
				@Override
				public void actionPerformed(ActionEvent e) {
					offscreen=null;
					drawingArea.repaint();
					}
				}));
			AbstractAction.class.cast(this.cboxHorizontalMedianNorm.getAction()).putValue( Action.SHORT_DESCRIPTION, "Ignore rows having a length on reference !=16384 which is the std length for indexcov" );
			
			menu.add(this.cboxHideHighStdDev=new JCheckBoxMenuItem(new AbstractAction("Hide High stddev") {
				@Override
				public void actionPerformed(ActionEvent e) {
					offscreen=null;
					drawingArea.repaint();
					}
				}));
			AbstractAction.class.cast(this.cboxHideHighStdDev.getAction()).putValue( Action.SHORT_DESCRIPTION, "Ignore rows with High Stddev" );			
			}
			
			
			this.srcDict = srcDict;
			
			try(TabixFileReader tbr = new TabixFileReader(tabixFileUri)) {
				//read samples
				final String line = tbr.readLine();
				if(line==null) {		
					throw new IOException( "Cannot read first line of input");
					}
				final String tokens[] = CharSplitter.TAB.split(line);
				if(tokens.length<4 ||
					!tokens[0].equals("#chrom") ||
					!tokens[1].equals("start") ||
					!tokens[2].equals("end")) {
					throw new IOException("bad first line "+line );
					}
				
				this.helper.initialize(tokens);
				
				final Vector<Sample> vSamples = new Vector<>(tokens.length);
				for(int i=3;i< tokens.length;i++) {
					final Sample sn = new Sample(tokens[i],helper.getDisplayName(tokens[i]), i);
					// generate colors : https://stackoverflow.com/questions/223971
					sn.color = helper.getColorForSample(sn.getSrcName());
					vSamples.add(sn);
					}
				final SmartComparator smart=new SmartComparator();
				Collections.sort(vSamples, (A,B)->smart.compare(A.getDisplayName(), B.getDisplayName()));
				this.jlistSamples = new JList<Sample>(vSamples);
				this.jlistSamples.getSelectionModel().setSelectionMode(ListSelectionModel.MULTIPLE_INTERVAL_SELECTION);
				
				if(choose_n_random_samples_for_observed>=0) {
					/* check if there is only one sample, if true, set the value of observed sample */
					this.jlistSamples.addListSelectionListener(AE->{
						if(AE.getValueIsAdjusting()) return;
						if(this.jlistSamples.getSelectionModel().getSelectedItemsCount()!=1) {
							XFrame.this.observed_sample=null;
							}
						else
							{
							XFrame.this.observed_sample=this.jlistSamples.getSelectedValue();
							}
						});
					}
				this.jlistSamples.addListSelectionListener(AE->samplesSelectionchanged());
				this.jlistSamples.setCellRenderer(new DefaultListCellRenderer() {
					public Component getListCellRendererComponent(javax.swing.JList<?> list, Object value, int index, boolean isSelected, boolean cellHasFocus) {
						final Component c = super.getListCellRendererComponent(list, value, index, isSelected, cellHasFocus);
						if(value!=null && value instanceof Sample) {
							final Sample sn =Sample.class.cast(value);
							if(c instanceof JComponent) {
								JComponent.class.cast(c).setToolTipText(sn.getDisplayName());
								}
							if(!isSelected) {
								c.setForeground(sn.color);
								}
						}
						return c;
					};
				});
				
				// get chromosomes in the tabix
				final Set<String> setChroms =  tbr.getChromosomes();
				final Vector<String> vecChroms = new Vector<>(setChroms);
				//remove if not in dict
				vecChroms.removeIf(S->this.srcDict.getSequence(S)==null);
				if(vecChroms.isEmpty()) {
					throw new IllegalArgumentException("no common chromosomes between REF and "+tabixFileUri);
					}
				//sort on dict
				vecChroms.sort((A,B)->Integer.compare(
						this.srcDict.getSequenceIndex(A),
						this.srcDict.getSequenceIndex(B))
						);
				this.jcomboxChromosomes = new JComboBox<>(vecChroms);
				this.jcomboxChromosomes.setSelectedIndex(0);
				this.jcomboxChromosomes.setEditable(false);
				this.jcomboxChromosomes.addActionListener((AE)->chromSelectionchanged());
				}
			
			final JPanel mainPanel=new JPanel(new BorderLayout());
			this.setContentPane(mainPanel);
			
			final JTabbedPane jTabbedPane = new JTabbedPane();
			mainPanel.add(jTabbedPane,BorderLayout.CENTER);
			final JPanel viewPane= new JPanel(new BorderLayout());
			jTabbedPane.addTab("View", viewPane);
			
			/** navigation */
			final JPanel navPane = new JPanel(new FlowLayout(FlowLayout.LEADING));
			viewPane.add(navPane,BorderLayout.NORTH);
			
			
			JLabel label = new JLabel("Location:", JLabel.RIGHT);
			navPane.add(label);
			this.history.add(this.srcDict.getSequence(0));
			this.jtextFieldLocation= new JTextField(this.history.get(0).getContig(),10);
			this.history.add(this.srcDict.getSequence(0));
			this.index_in_history=0;
			navPane.add(this.jtextFieldLocation);
			label.setLabelFor(this.jtextFieldLocation);
			final Action actionGo = new AbstractAction("Load") {
				@Override
				public void actionPerformed(ActionEvent e)
					{
					pushHistory();
					updateHyperlinks();
					updateGff3Table();
					updateROITable();
					offscreen=null;
					drawingArea.repaint();
					}
				};
			navPane.add(new JButton(actionGo));
			this.jtextFieldLocation.addActionListener(actionGo);
			navPane.add(new JSeparator());
			label = new JLabel("Chroms:", JLabel.RIGHT);
			navPane.add(label);
			navPane.add(this.jcomboxChromosomes);
			label.setLabelFor(this.jcomboxChromosomes);
			navPane.add(new JSeparator());
			this.jcboxPerSample = new JCheckBox("Per Sample", false);
			this.jcboxPerSample.addActionListener((AE)->samplesSelectionchanged());//will call repaint anyway...
			navPane.add(this.jcboxPerSample);
			
			this.jcboxShowName = new JCheckBox("Names", false);
			this.jcboxShowName.addActionListener((AE)->samplesSelectionchanged());//will call repaint anyway...
			navPane.add(this.jcboxShowName);
			
			navPane.add(new JSeparator());
			final JComboBox<ZoomAction> zoomComboBox = new JComboBox<>(
						new ZoomAction[] {
						new ZoomAction(0.1),
						new ZoomAction(0.25),
						new ZoomAction(0.5),
						new ZoomAction(0.75),
						new ZoomAction(2.0),
						new ZoomAction(3.0),
						new ZoomAction(5.0),
						new ZoomAction(10.0),
						new ZoomAction(20.0),
						new ZoomAction(50.0),
						new ZoomAction(100.0)
						}
					);
			zoomComboBox.setEditable(false);
			zoomComboBox.setSelectedIndex(0);
			navPane.add(zoomComboBox);
			final JButton zoomButton = new JButton(new AbstractAction("Zoom") {
				@Override
				public void actionPerformed(ActionEvent e)
					{
					final ZoomAction za = (ZoomAction)zoomComboBox.getSelectedItem();
					if(za==null) return;
					za.actionPerformed(e);
					}
				});
			navPane.add(zoomButton);
			navPane.add(new JSeparator());
			navPane.add(new JButton(new ShiftAction("<<<",-0.9)));
			navPane.add(new JButton(new ShiftAction("<<",-0.5)));
			navPane.add(new JButton(new ShiftAction("<",-0.1)));
			navPane.add(new JButton(new ShiftAction(">",0.1)));
			navPane.add(new JButton(new ShiftAction(">>",0.5)));
			navPane.add(new JButton(new ShiftAction(">>>",0.9)));
			navPane.add(new JSeparator());
			navPane.add(new JButton(new AbstractAction("Prev") {	
				@Override
				public void actionPerformed(ActionEvent arg0) {
					if(index_in_history>0) {
						index_in_history--;
						final Locatable loc = history.get(index_in_history);
						jtextFieldLocation.setText(loc.getContig()+":"+loc.getStart()+"-"+loc.getEnd());
						updateHyperlinks();
						updateGff3Table();
						updateROITable();
						offscreen=null;
						drawingArea.repaint();
						}
					}
				}));
			navPane.add(new JButton(new AbstractAction("Next") {	
				@Override
				public void actionPerformed(ActionEvent arg0) {
					if(index_in_history+1< history.size()) {
						index_in_history++;
						final Locatable loc = history.get(index_in_history);
						jtextFieldLocation.setText(loc.getContig()+":"+loc.getStart()+"-"+loc.getEnd());
						updateHyperlinks();
						updateGff3Table();
						updateROITable();
						offscreen=null;
						drawingArea.repaint();
						}
					}
				}));
			
			JPanel pane2 = new JPanel(new BorderLayout(5, 5));
			pane2.setBorder(BorderFactory.createTitledBorder("Samples N="+StringUtils.niceInt(this.jlistSamples.getModel().getSize())));
			pane2.add(new JScrollPane(this.jlistSamples),BorderLayout.CENTER);
			pane2.setPreferredSize(new Dimension(200,10));
			viewPane.add(pane2,BorderLayout.WEST);
			
			/** drawing area itself */
			this.drawingArea = new JPanel(null, true) {
				@Override
				public String getToolTipText(final MouseEvent event)	{
					final SimpleInterval loc =getUserInterval().orElse(null);
					if(loc==null) return "";
					int x1 = loc.getStart() + (int)((event.getX()/(double)drawingArea.getWidth())*loc.getLengthOnReference());
					return loc.getContig()+":"+StringUtils.niceInt(x1);
					}
				@Override
				protected void paintComponent(Graphics g) {
					paintDrawingArea(Graphics2D.class.cast(g));
					}
				};
			this.drawingArea.setOpaque(true);
			
			this.drawingArea.addComponentListener(new ComponentAdapter() {
				public void componentResized(java.awt.event.ComponentEvent e) {
					drawingArea.repaint();
				};
			});
			
			viewPane.add(this.drawingArea,BorderLayout.CENTER);
			
			/** ref tab */
			jTabbedPane.addTab("REF", new JScrollPane( new JTable(new SwingSequenceDictionaryTableModel(this.srcDict))));
			
			{
			/** gff3 tab */
			final JTable jtableGff3=  new JTable(this.gff3TableModel=new SwingGff3TableModel());
			jtableGff3.setAutoResizeMode(JTable.AUTO_RESIZE_OFF);
			final JPanel jpanelgff3 = new JPanel(new BorderLayout());
			jpanelgff3.add(new JScrollPane(jtableGff3),BorderLayout.CENTER);
			jpanelgff3.setBorder(BorderFactory.createTitledBorder("MAX="+StringUtils.niceInt(MAX_GFF3_ROWS)));
			final String titleTabGff3="GFF";
			jTabbedPane.addTab(titleTabGff3,jpanelgff3 );
			}
			
			{
			/** roi tab */
			final JTable jtableROI=  new JTable(this.roiTableModel=new AbstractGenericTableModel<Interval>()
					{
					@Override
					public int getColumnCount() {
						return 4;
						}
					public java.lang.Class<?> getColumnClass(int columnIndex) {
						switch(columnIndex) {
						case 0: return String.class;
						case 1: return Integer.class;
						case 2: return Integer.class;
						case 3: return String.class;
						default: return Object.class;
						}
						}
					public String getColumnName(int columnIndex) {
							switch(columnIndex) {
							case 0: return "CHROM";
							case 1: return "START";
							case 2: return "END";
							case 3: return "NAME";
							default: return null;
							}
						}
					@Override
					public Object getValueOf(final Interval r, int columnIndex) {
							switch(columnIndex) {
								case 0: return r.getContig();
								case 1: return r.getStart();
								case 2: return r.getEnd();
								case 3: return r.getName();
								default: return null;
							}
						}
					});
			jtableROI.setAutoResizeMode(JTable.AUTO_RESIZE_OFF);
			final JPanel jpanelRoi = new JPanel(new BorderLayout());
			jpanelRoi.add(new JScrollPane(jtableROI),BorderLayout.CENTER);
			jpanelRoi.setBorder(BorderFactory.createTitledBorder("ROI"));
			final String titleTabROI="ROI";
			jTabbedPane.addTab(titleTabROI,jpanelRoi );
			}
			
			
			
			
			/* open close operations */
			this.addWindowListener(new WindowAdapter() {
				public void windowOpened(java.awt.event.WindowEvent e) {
					drawingArea.repaint();
					}
				public void windowClosed(java.awt.event.WindowEvent e)
					{
					runOnClose();
					}
				});
			
			
			
			/** mouse listener */
			final MouseAdapter mouse= new MouseAdapter() {
				Integer mouseStart = null;
				Integer mousePrev = null;
				public void mousePressed(final MouseEvent e) 
					{
					mouseStart = e.getX();
					mousePrev = null;
					e.getComponent().setCursor(Cursor.getPredefinedCursor(Cursor.CROSSHAIR_CURSOR));
					}
				public void mouseDragged(final MouseEvent e) {
					final Component c= e.getComponent();
					final Graphics2D g=(Graphics2D)c.getGraphics();
					g.setXORMode(g.getBackground());
					
					if(mousePrev!=null) {
							g.fillRect(
									Math.min(mouseStart, mousePrev),
									0,
									Math.abs(mouseStart-mousePrev),
									c.getHeight()
									);
							}
					mousePrev= e.getX();
					g.setPaintMode();
					}
				public void mouseReleased(final MouseEvent e){
					final Component c= e.getComponent();
					c.setCursor(Cursor.getDefaultCursor());
					if(mousePrev==null) return;
					Optional<SimpleInterval> optR = getUserInterval();
					if(!optR.isPresent())	 return ;
					int pixMin = Math.min(mouseStart,mousePrev);
					int pixMax = Math.max(mouseStart,mousePrev);
					final Locatable loc = optR.get();
					final int pos1 = (int)( loc.getStart()+ ((pixMin)/(double)c.getWidth())*loc.getLengthOnReference());
					int pos2 = (int)( loc.getStart()+ ((pixMax)/(double)c.getWidth())*loc.getLengthOnReference());
					if(pos1>=pos2) pos2=pos1+1;
					jtextFieldLocation.setText(loc.getContig()+":"+pos1+"-"+pos2);
					pushHistory();
					updateHyperlinks();
					updateGff3Table();
					updateROITable();
					XFrame.this.offscreen=null;
					mouseStart=null;
					mousePrev=null;
					XFrame.this.drawingArea.repaint();
					}
				};
			this.drawingArea.addMouseListener(mouse);
			this.drawingArea.addMouseMotionListener(mouse);
			this.drawingArea.setToolTipText("");
			
			if(roiBedPath!=null) {
				try(BedLineReader br= BedLineReader.openPath(roiBedPath)) {
					br.setContigNameConverter(ContigNameConverter.fromOneDictionary(this.srcDict));
					br.stream()
						.map(B->new Interval(B.getContig(),B.getStart(),B.getEnd(),false,StringUtils.ifBlank( B.getOrDefault(3,""), B.toNiceString())))
						.forEach(R->roiTreeMap.put(R, R));
					}
				}
			}
		
		private void doMenuSaveAs() {
			final File prefDir = PreferredDirectory.get(SwingIndexCov.class);
			final JFileChooser chooser= new JFileChooser(prefDir);
			final Optional<SimpleInterval> optR = getUserInterval();
			if(optR.isPresent()) {
				final Locatable loc = optR.get();
				final String fname = loc.getContig()+"_"+loc.getStart()+"_"+loc.getEnd()+".png";
				chooser.setSelectedFile(prefDir==null?new File(fname):new File(prefDir,fname));
				}
			
			if(chooser.showSaveDialog(drawingArea)!=JFileChooser.APPROVE_OPTION) return;
			final File f = chooser.getSelectedFile();
			if(f.exists() && JOptionPane.showConfirmDialog(this, "File "+f.getName()+" exists. Overwite ?", "Overwite ?", JOptionPane.OK_CANCEL_OPTION, JOptionPane.WARNING_MESSAGE, null)!=JOptionPane.OK_OPTION)
				{
				return;
				}
			PreferredDirectory.update(f);
			try {
				final BufferedImage img = new BufferedImage(drawingArea.getWidth(), drawingArea.getHeight(), BufferedImage.TYPE_INT_RGB);
				final Graphics2D g = img.createGraphics();
				g.setColor(Color.WHITE);
				g.fillRect(0, 0, img.getWidth(), img.getHeight());
				drawingArea.paintComponents(g);
				g.dispose();
				ImageIO.write(img,f.getName().toLowerCase().endsWith(".png")?"PNG":"JPG", f);
				}
			catch(final Throwable err ) {
				ThrowablePane.show(XFrame.this, err);
				}
			}
		
		private void updateHyperlinks() {
			this.jmenuHyperlinks.removeAll();
			final Optional<SimpleInterval> optR = getUserInterval();
			if(optR.isPresent()) {
				if(!Desktop.isDesktopSupported() && Desktop.getDesktop().isSupported(Desktop.Action.BROWSE)) return;
				final UrlSupplier urlSupplier = new UrlSupplier(this.srcDict);
				urlSupplier.of(optR.get()).stream().forEach(U->{
					final AbstractAction action = new AbstractAction(U.getLabel())
						{
						@Override
						public void actionPerformed(final ActionEvent e)
							{
							try {
								Desktop.getDesktop().browse(new URI(U.getUrl()));
								}
							catch(final Throwable err) {
								JOptionPane.showInputDialog(XFrame.this,"URL",U.getUrl());
								}
							}
						};
					action.putValue(AbstractAction.LONG_DESCRIPTION, U.getLabel());
					action.putValue(AbstractAction.SHORT_DESCRIPTION, U.getLabel());
					action.putValue(AbstractAction.NAME, U.getLabel());
					final JMenuItem mi = new JMenuItem(action);
					this.jmenuHyperlinks.add(mi);
					});
				}
			}
		
		private void updateROITable() {
			final Locatable loc = getUserInterval().orElse(null);
			if(this.roiTreeMap.isEmpty() || loc==null) {
				this.roiTableModel.setRows(Collections.emptyList());
				}
			else
				{
				this.roiTableModel.setRows(this.roiTreeMap.getOverlapping(loc).stream().collect(Collectors.toList()));
				}
			}
		
		private void updateGff3Table()  {
			final Locatable loc = getUserInterval().orElse(null);

			if(this.gff3Path==null || loc==null) {
				this.gff3TableModel.setRows(Collections.emptyList());
				return;
				}
			final List<Gff3Feature> lines= new ArrayList<>();
			try(TabixReader tbr = new TabixReader(this.gff3Path.toString())) {
				final Gff3Codec codec = new Gff3Codec(Gff3Codec.DecodeDepth.SHALLOW);
				final TabixReader.Iterator iter0 = tbr.query(loc.getContig(), loc.getStart(), loc.getEnd());
				final TabixIteratorLineReader iter1 = new TabixIteratorLineReader(iter0);
				final LineIterator iter = new LineIteratorImpl(iter1);
				while(!codec.isDone(iter) && lines.size()< MAX_GFF3_ROWS) {
					final Gff3Feature feature = codec.decode(iter);
					if(feature==null) continue;
					lines.add(feature);
					}
				codec.close(iter);
				}
			catch(final Throwable err) {
				lines.clear();
				}
			this.gff3TableModel.setRows(lines);
			}
		
		/** 'observed' sample will, change, choose 10 randoms and update gui */
		private void updateObservedSample(final Sample sample) {
			if(choose_n_random_samples_for_observed<0) {
				observed_sample=null;
				return;
				}
			else if(sample==null ) {
				observed_sample=null;
				jlistSamples.getSelectionModel().clearSelection();
				}
			else
				{
				final Random random=new Random(System.currentTimeMillis());
				final List<Integer> remains_indices = new ArrayList<>(this.jlistSamples.getModel().getSize());
				final List<Integer> new_selected_indices= new ArrayList<>(this.choose_n_random_samples_for_observed);
				// save all samples in list 'remains'
				for(int i=0;i< this.jlistSamples.getModel().getSize();++i) {
					final Sample sn=this.jlistSamples.getModel().getElementAt(i);
					// add all but observed sample
					if(sn!=sample)  {
						remains_indices.add(i);
						}
					else
						{
						new_selected_indices.add(i);
						}
					}
				// shfulle list
				Collections.shuffle(remains_indices,random);
				// choose n random items
				while(this.choose_n_random_samples_for_observed >0 && 
					new_selected_indices.size()< this.choose_n_random_samples_for_observed && !remains_indices.isEmpty()) {
					final Integer idx =remains_indices.get(remains_indices.size()-1);
					remains_indices.remove(remains_indices.size()-1);
					new_selected_indices.add(idx);
					}
				final int new_indices[] = new_selected_indices.stream().mapToInt(V->V.intValue()).sorted().toArray();
				jlistSamples.setSelectedIndices(new_indices);
				}
			samplesSelectionchanged();
			observed_sample=sample;
			if(this.jmenu_observed_sample!=null) {
				this.jmenu_observed_sample.setText(observed_sample==null?"Observed Sample":observed_sample.getDisplayName());
				}
			}
		
		private void samplesSelectionchanged() {
			this.offscreen=null;
			this.drawingArea.repaint();
			}
		private void chromSelectionchanged() {
			this.offscreen=null;
			int i=this.jcomboxChromosomes.getSelectedIndex();
			String loc="";
			if(i>=0) {
				final String ctg=this.jcomboxChromosomes.getModel().getElementAt(i);
				final SAMSequenceRecord ssr = this.srcDict.getSequence(ctg);
				loc=ssr.getContig()+":1-"+ssr.getSequenceLength();
				}
			this.jtextFieldLocation.setText(loc);
			pushHistory();
			updateHyperlinks();
			updateGff3Table();
			updateROITable();
			this.drawingArea.repaint();
			}
		
		private void runOnClose() {
			this.helper.dispose();
			stopDrawingThread();
 			}
		
		private void paintDrawingArea(final Graphics2D g) {
			if(drawingArea.getWidth()==0) return;
			if(drawingArea.getHeight()==0) return;
			if(offscreen==null || offscreen.getWidth()!=drawingArea.getWidth() ||  offscreen.getWidth()!=drawingArea.getWidth()) {
				startDrawingThread();
				return;
				}
			g.drawImage(offscreen,0,0,null);
			}

		
		private synchronized void stopDrawingThread() {
			if(currentThread!=null) {
				currentThread.abort_flag=true;
				}
			currentThread=null;
			}
		
		private synchronized void startDrawingThread() {
			stopDrawingThread();
			final Plotter plotter = new Plotter();
			plotter.tabixUri = this.tabixFileUri;
			plotter.width = this.drawingArea.getWidth();
			plotter.height = this.drawingArea.getHeight();
			plotter.per_sample = this.jcboxPerSample.isSelected();
			plotter.interval = getUserInterval().orElse(null);
			plotter.gff3Path = this.gff3Path;
			plotter.helper = this.helper;
			plotter.showNames = this.jcboxShowName.isSelected();
			plotter.roiTreeMap = this.roiTreeMap;
			plotter.the_observed_sample = this.observed_sample;
			plotter.smooth = this.cboxSmooth.isSelected();
			plotter.ignore_length_is_not_16384 =  this.cboxHideLengthIsNot16384.isSelected();
			plotter.apply_horizonal_median_norm = this.cboxHorizontalMedianNorm.isSelected();
			plotter.skip_high_stddev =  this.cboxHideHighStdDev.isSelected();
			final List<Sample> L2 = jlistSamples.getSelectedValuesList();
			plotter.samples = new ArrayList<>();
			if(L2==null || L2.isEmpty()) {
				for(int i=0;i<jlistSamples.getModel().getSize();i++) {
					plotter.samples.add(jlistSamples.getModel().getElementAt(i));
					}
				}
			else
				{
				final Set<String> set = L2.stream().map(S->S.getSrcName()).collect(Collectors.toSet());
				for(int i=0;i<jlistSamples.getModel().getSize();i++) {
					final Sample sn = jlistSamples.getModel().getElementAt(i);
					if(!set.contains(sn.getSrcName())) continue;
					plotter.samples.add(sn);
					}
				}
			this.currentThread = plotter;
			this.currentThread.start();
			}
		
		private final Optional<SimpleInterval> getUserInterval() {
			String s = this.jtextFieldLocation.getText().trim();
			s = s.replaceAll(",","");
			if(StringUtil.isBlank(s)) return Optional.empty();
			try {
				final Optional<SimpleInterval> opt= new IntervalParser(this.srcDict).
					enableWholeContig().
					apply(s);
				return opt;
				}
			catch(final Throwable err) {
			    err.printStackTrace();
				return Optional.empty();
				}
			}
		
		private void pushHistory() {
			final Optional<SimpleInterval> optR=  getUserInterval();
			if(!optR.isPresent()) return;
			if(this.index_in_history+1<this.history.size()) {
				this.history.subList(this.index_in_history+1, this.history.size()).clear();
				}
			this.history.add(optR.get());
			this.index_in_history++;
			this.offscreen=null;
			this.drawingArea.repaint();
			}
		}
	
	
	/** build a default SAMSequenceDictionary if it was not specified with option -R */
	private static SAMSequenceDictionary buildDefaultDict(final Component owner,final String uri) {
		LOG.warn("building default dict for "+uri);
		final Map<String, Integer> contig2len = new LinkedHashMap<>();
		try(TabixFileReader tbr= new TabixFileReader(uri)) {
			for(;;) {
				final String line = tbr.readLine();
				if(line==null) break;
				if(line.startsWith("#")) continue;
				final String[] tokens = CharSplitter.TAB.split(line, 4);
				final String ctg = tokens[0];
				final int len = Math.max(contig2len.getOrDefault(ctg, 0),Integer.parseInt(tokens[2]));
				contig2len.put(ctg, len);
				}
			final SmartComparator cmp=new SmartComparator();
			return new SAMSequenceDictionary(
					contig2len.entrySet().
						stream().
						map(KV->new SAMSequenceRecord(KV.getKey(), KV.getValue())).
						sorted((A,B)->cmp.compare(A.getContig(), B.getContig())).
						collect(Collectors.toList())
					);
			}
		catch(final IOException err) {
			throw new RuntimeIOException(err);
			}
		}
	
	
	@Override
	public int doWork(final List<String> args) {
		try {
			final Helper helper;
			if(this.jexlCode==null) {
				helper = new DefaultHelper();
			} else
				{
				try {
					helper = new JexlHelper(this.jexlCode);
					}
				catch(final Throwable err) {
					LOG.error(err);
					return -1;
					}
				}
			
			final String input = oneFileOrNull(args);
			JFrame.setDefaultLookAndFeelDecorated(true);
			final File inputFile;
			if(input==null)
				{
				final JFileChooser jfc = new JFileChooser(PreferredDirectory.get(SwingIndexCov.class));
				jfc.setFileFilter(new FileFilter() {
					@Override
					public String getDescription() {
						return "bed.gz";
						}
					
					@Override
					public boolean accept(final File f) {
						if(f.isDirectory()) return true;
						if(f.isFile() && f.canRead()) {
							final String fname= f.getName();
							if(!fname.endsWith(".bed.gz")) return false;
							return TabixFileReader.isValidTabixFile(f);
							}
						return false;
					}
				});
				if(jfc.showOpenDialog(null)!=JFileChooser.APPROVE_OPTION) return -1;
				inputFile = jfc.getSelectedFile();
				if(inputFile==null) return -1;
				}
			else
				{
				inputFile= new File(input);
				}
			if(!TabixFileReader.isValidTabixFile(inputFile)) {
				LOG.error("not a valid tabix file :"+inputFile);
				return -1;
				}
				
			final SAMSequenceDictionary dict = this.dictSource==null?
				buildDefaultDict(null, input):
				SequenceDictionaryUtils.extractRequired(this.dictSource)
				;
			try {
				final XFrame frame = new XFrame(
						dict,input.toString(),
						this.gff3Path,
						this.roiBedPath,
						helper,
						this.choose_n_random_samples_for_observed
						);
				SwingUtilities.invokeLater(()->{
					final Dimension dim= Toolkit.getDefaultToolkit().getScreenSize();
					frame.setBounds(50, 50, dim.width-100, dim.height-100);
					frame.setVisible(true);
				});
			} catch(final Throwable err) {
				ThrowablePane.show(null, err);
				}
			return 0;
			}
		catch(final Throwable err) {
			LOG.error(err);
			return -1;
			}
		}
	
	public static void main(String[] args) {
		new SwingIndexCov().instanceMain(args);
	}

}
