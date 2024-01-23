#!/usr/bin/env python
# coding: utf-8

# In[1]:


import os
os.getcwd()
os.chdir('/home/woodcrob/git/budgerigar')


# In[2]:


os.getcwd()


# In[3]:


from ete3 import Tree, faces, AttrFace, TreeStyle, NodeStyle

# Read tree
with open('output_6_3species_per_genus/rerooted/starting_species_tree.newick') as f:
    tree1 = f.read().strip()
    tree1 = tree1.replace('[&R] ','')
tree = Tree(tree1, format=1)


# In[4]:


# Read taxonomy
import polars as pl
taxonomy = pl.read_csv('output_6_3species_per_genus/taxonomy_for_tax2tree.tsv',has_header=False, separator='\t')

taxonomy.columns = ['leaf','taxonomy']
taxonomy = taxonomy.with_columns(
    pl.col('taxonomy').str.split(';').list.get(0).alias('kingdom'),
    pl.col('taxonomy').str.split(';').list.get(1).alias('phylum'),
    pl.col('taxonomy').str.split(';').list.get(2).alias('class'),
    pl.col('taxonomy').str.split(';').list.get(3).alias('order'),
    pl.col('taxonomy').str.split(';').list.get(4).alias('family'),
    pl.col('taxonomy').str.split(';').list.get(5).alias('genus'),
    pl.col('taxonomy').str.split(';').list.get(6).alias('species')
)


# In[5]:


# Work out the colouring - how many phyla are there? Do in descending order of abundance
# print(taxonomy.groupby('phylum').count())
phya_counts = taxonomy.groupby('phylum').count().sort('count', descending=True)
phyla = phya_counts['phylum'].to_list()
num_phy = len(phyla)

import seaborn
colours = seaborn.color_palette(n_colors=num_phy).as_hex()
print(num_phy, colours)


# In[ ]:


# for the phylum level, plot using ete3

def layout(node):
    if node.is_leaf():
        N = AttrFace("name", fsize=50)
        faces.add_face_to_node(N, node, 0, position="aligned")

leaves_in_tree = set([])
for n in tree.traverse():
    if n.is_leaf(): leaves_in_tree.add(n.name)

# For each phylum, get the leaves
for phylum in phyla:
    leaves = taxonomy.filter(pl.col('phylum') == phylum)['leaf'].to_list()
    mrca = tree.get_common_ancestor([l for l in leaves if l in leaves_in_tree])
    mrca.set_style(NodeStyle(bgcolor=colours.pop()))
    mrca.name = phylum
    mrca.add_face(AttrFace("name", fsize=20), column=0, position="branch-right")

# Rename the tips to be their taxonomy instead
for leaf in tree.get_leaves():
    leaf.name = taxonomy.filter(pl.col('leaf') == leaf.name)['taxonomy'].to_list()[0]

ts = TreeStyle()
ts.layout_fn = layout
ts.show_leaf_name = False

ts.mode = "c"
ts.root_opening_factor = 1

# tree.show(tree_style=ts)


# In[ ]:


# Appears to kill the kernel..
tree.render('output_6_3species_per_genus/rerooted/starting_species_tree.svg', tree_style=ts)

