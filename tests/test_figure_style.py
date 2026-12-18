"""Run with python -m unittest discover -s tests -p test_figure_style.py."""
import unittest
from io import BytesIO

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
import pandas as pd
from PIL import Image

from modules.publication_plots import publication_enrichment_figure
from modules.plotting import figure_bytes, enrichment_figure
from modules.hub_plots_v2 import network_figure, consensus_centrality_figure


class FigureTests(unittest.TestCase):
    def setUp(self):
        self.frame = pd.DataFrame({
            "ID": ["1", "2"], "Description": ["protein kinase binding", "regulation of " * 9],
            "p.adjust": [.001, .01], "Count": [7, 2], "GeneRatio": ["7/20", "2/20"],
        })
        self.tables = {"go_mf_reduced": self.frame}

    def tearDown(self):
        plt.close("all")

    def test_split_and_exports(self):
        before = self.frame.copy()
        old = matplotlib.rcParams["svg.fonttype"]
        fig = publication_enrichment_figure(self.tables)
        left, right = fig.axes
        self.assertEqual([b.get_width() for b in left.patches], [2, 3])
        self.assertEqual([b.get_width() for b in right.patches], [2, 7])
        self.assertTrue(left.xaxis_inverted())
        self.assertEqual(left.get_xlim()[1], 0)
        self.assertEqual(right.get_xlim()[0], 0)
        self.assertEqual(left.xaxis.label.get_fontsize(), 15)
        self.assertIn(b"<text", figure_bytes(fig, "svg"))
        self.assertIn(b"/FontFile2", figure_bytes(fig, "pdf"))
        with Image.open(BytesIO(figure_bytes(fig, "png"))) as image:
            self.assertAlmostEqual(image.info["dpi"][0], 600, places=1)
        self.assertEqual(old, matplotlib.rcParams["svg.fonttype"])
        pd.testing.assert_frame_equal(before, self.frame)

    def test_keys_and_selection(self):
        for kind, expected in [("Horizontal bar", "GO-MF"), ("Dot plot", "7")]:
            f = publication_enrichment_figure(self.tables, plot_type=kind,
                selected_term_ids={"GO-MF": ["1"]})
            self.assertIn(expected, [x.get_text() for x in f.axes[0].get_legend().texts])
            self.assertEqual(len(f.axes[0].get_yticklabels()), 1)
        f = enrichment_figure(pd.DataFrame({"description": ["term"], "fdr": [.03],
                                             "number_of_genes": [4]}), "STRING")
        self.assertIsNone(f._suptitle)
        self.assertEqual(f.axes[0].get_legend().get_title().get_text(), "Gene count")
        self.assertFalse(publication_enrichment_figure({}).axes[0].axison)

    def test_network_and_ranks(self):
        g = nx.DiGraph()
        g.add_edge("AKT1", "EGFR", sign="neg")
        f = network_figure(g, {"AKT1"})
        labels = [t.get_text() for t in f.axes[0].texts]
        for name in ("AKT1", "EGFR", "−"):
            self.assertIn(name, labels)
        self.assertFalse(network_figure(g, show_labels=False, show_regulatory_signs=False).axes[0].texts)
        df = pd.DataFrame({"Gene": ["A", "B"], "Degree": [2, 1], "Betweenness": [.1, .2],
                           "Closeness": [.2, .1], "Eigenvector": [.6, .5],
                           "4/4 consensus hub": [True, False]})
        f = consensus_centrality_figure(df, 1)
        self.assertEqual([ax.get_yticklabels()[0].get_text() for ax in f.axes], list("ABAA"))
        self.assertTrue(all(not ax.get_title(loc="left") for ax in f.axes))
        self.assertEqual([ax.get_xlabel() for ax in f.axes],
                         ["Degree", "Betweenness", "Closeness", "Eigenvector"])
        self.assertEqual([ax.texts[0].get_text() for ax in f.axes], list("ABCD"))
