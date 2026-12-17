// Mode-dependent references shared by article and appendix content.
#let choose-ref(mode, target, standalone, combined) = {
  if mode == "combined" { link(target)[#combined] } else { [#standalone] }
}
#let choose-text(mode, standalone, combined) = {
  if mode == "combined" { combined } else { standalone }
}
#let appendix-title(mode, letter, combined-title, standalone-title, target) = {
  if mode == "combined" {
    [#heading(level: 1, outlined: true)[Appendix #letter—#combined-title] #target]
  } else {
    [#heading(level: 1, outlined: true)[#standalone-title] #target]
  }
}
