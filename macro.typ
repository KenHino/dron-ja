#let substack(..args) = {
   let pos = args.pos()
   if pos.len() == 3 {
     $ #(args.at(0))^(#(args.at(1)))_(#(args.at(2))) $
   } else if pos.len() == 4 {
     $ #(args.at(0))limits(script(#(args.at(2))))^(#(args.at(1)))_(#(args.at(3))) $
   } else {
     panic("substack expects 3 or 4 arguments.")
   }
 }

// nuclei
#let H1 = super([1], typographic: false, baseline: -0.4em, size: 0.6em) + "H"
#let N14 = super([14], typographic: false, baseline: -0.4em, size: 0.6em) + "N"
#let C13 = super([13], typographic: false, baseline: -0.4em, size: 0.6em) + "C"
#let F19 = super([19], typographic: false, baseline: -0.4em, size: 0.6em) + "F"
#let P31 = super([31], typographic: false, baseline: -0.4em, size: 0.6em) + "P"