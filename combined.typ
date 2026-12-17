// Lewontin's Plateau: self-contained review PDF with appendices
#import "manuscript-content.typ": article-document
#import "supplement-content.typ": appendix-document

#set document(title: [Lewontin’s Plateau: manuscript and appendices], author: ("Erik Garrison", "Shuo Cao", "Farnaz Salehi"))
#article-document(mode: "combined")
#pagebreak()
#appendix-document(mode: "combined")
