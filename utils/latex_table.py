import os
import subprocess

#LaTeX tables as .tex, .pdf and .jpg
def save_table(name,tex):
	"""Write tex to <name>.tex and compile it to <name>.pdf and <name>.jpg (needs pdflatex and pdftoppm)."""
	folder=os.path.dirname(name)
	os.makedirs(folder,exist_ok=True)
	with open(name + ".tex","w") as f:
		f.write(tex)
	subprocess.run(["pdflatex","-interaction=nonstopmode","-output-directory",folder,name + ".tex"],check=True,stdout=subprocess.DEVNULL)
	subprocess.run(["pdftoppm","-jpeg","-r","300","-singlefile",name + ".pdf",name],check=True)
	for ext in ["aux","log","out"]:
		if os.path.exists(name + "." + ext):
			os.remove(name + "." + ext)
	print("Saved " + name + ".{tex,pdf,jpg}")
def captioned(caption,body,width,packages=""):
	"""Standalone document with a captioned table of the given width."""
	return (r"""\documentclass[border=12pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{caption}
""" + packages + r"""\captionsetup{font=small,labelfont=bf}
\begin{document}
\begin{minipage}{""" + width + r"""}
\captionof{table}{""" + caption + r"""}
\centering
""" + body + r"""
\end{minipage}
\end{document}
""")
