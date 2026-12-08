# PhyTreesMerger
A perl code to display merged support values from multiple phylogenetic trees made from the same set of  elements. 

MultiPhyloTreesMerger.pl (any number of trees, files or a folder)

perl MultiPhyloTreesMerger.pl JOB raxml.nwk mrbayes.nwk fastme.nwk iqtree.nwk
perl MultiPhyloTreesMerger.pl JOB /path/to/trees/

The first tree, or the first file in the folder, is the one that keeps its topology. Its support values come first in every label, followed by the other trees in the order given, for example 098/000/n-a/060 (The clade is present and no support value is available: n-a; the clade is not present: ---). The script prints which file stands at which position and records the order in the NEXUS header. The .tsv columns carry the real file names. It writes the same three output files as before, and it takes the same two placeholder options.

How folder mode works:
Sorting: files are sorted so that tree2 comes before tree10. Hidden files and sub-folders are ignored. The script also ignores its own earlier outputs if they are in that folder.
Skipped files: a file that isn't a tree (log, picture, empty or binary file) is skipped with a warning, and the rest are merged. A file you name explicitly that isn't a tree stops the script with an error.

Four optional settings:
--primary FILE makes a different file the primary tree.
--match '*.nwk' uses only matching files in the folder.
--strict stops instead of skipping a bad file.
If the same file shows up twice, it is used once, with a warning.

Example: 

**perl MultiPhyloTreesMerger.pl three_trees RAxML_ng.tre Min_Evo.tre Mr_Bayes.tre**
​

Trees used (the numbers in every label follow this order, separated by '/'):​
   1. primary  RAxML_ng.tre​
   2. tree2    Min_Evo.tre​
   3. tree3    Mr_Bayes.tre​
      
Primary tree: 12 internal branches labelled.

  found in tree2  (Min_Evo.tre): 12 of 12
  
  found in tree3  (Mr_Bayes.tre): 8 of 12
  
  
  ​Written: three_trees.merged.tree  three_trees.merged.nex  three_trees.merged.tsv
  
Folder:  /home/XXX/XXX/XXX​

![Example output phylogenetic Tree](https://github.com/bagdevi/PhyTreesMerger/blob/b2faf524006bbb7e74729ccb97cc5d5b63d52bb3/MultiPhyloTreeMerged.png)
