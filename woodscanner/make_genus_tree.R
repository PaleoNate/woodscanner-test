# =============================================================================
# make_genus_tree.R  -  makes data/genus_tree.tre (already done; for the record)
# =============================================================================
# The tree is the seed-plant tree of Smith & Brown (2018), in the version of the
# R package V.PhyloMaker2 (Jin & Qian 2022, "GBOTB.extended.WP"). It has about
# 72,600 species. Here it is cut down to ONE species per genus (the first one
# listed), so that each tip is a genus. No genus is added to the tree by hand.
#
# Run this only if you want to rebuild the tree. It needs:
#   install.packages("remotes"); remotes::install_github("jinyizju/V.PhyloMaker2")

library(ape)
data("GBOTB.extended.WP", package = "V.PhyloMaker2")
tree  <- GBOTB.extended.WP

genus <- sub("_.*", "", tree$tip.label)            # "Robinia_viscosa" -> "Robinia"
tree  <- keep.tip(tree, which(!duplicated(genus))) # keep one species per genus
tree$tip.label  <- sub("_.*", "", tree$tip.label)
tree$node.label <- NULL

write.tree(tree, "data/genus_tree.tre", digits = 6)
