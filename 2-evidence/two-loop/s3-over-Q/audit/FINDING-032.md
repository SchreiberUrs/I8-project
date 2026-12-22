# FINDING-032: "not yet a proof of cancellation" suggests that the twisted route could later prove cancellation; the two-loop paper says it cannot

**Severity:** should fix (the controller asked us to watch what the twisted computation can and cannot decide). The sentence is in the approved abstract (v4), so the decision is Urs's.

**Location.** Abstract (v4), sentence 17: "It is a necessary condition, **not yet** a proof of cancellation, but it brings within computational reach a full test that could rule out cancellation at order β³, or pass a necessary condition for it."

**Record.**
- Two-loop paper §9.5 (`I8/1-papers/src/two-loop/sec-state.tex`, "What the computation could decide"): "The outcome A ≡ −b³P would be a necessary condition only, because the twist may lose part of the class. **There is no path to establishing cancellation in this formulation.**"
- The paper's §1 says the same: "under those premises its computation could exclude cancellation, but not establish it".
- The note's body agrees: §1.1 l. 14, "in this formulation it cannot by itself establish cancellation"; §7.2, "a pass is a necessary condition only, since the twist may lose part of the class".

"Not yet" implies that a proof of cancellation is a later stage of the same programme. The sentence goes on to describe the full twisted computation, so the natural reading is that this computation, or a later one like it, could supply that proof. The record says the twisted formulation can exclude cancellation or pass a necessary condition, but never establish it. A proof would need something else, for example the untwisted computation or the injectivity of the twist on the class, which the paper calls open.

**Suggested wording, for Urs.** "It is a necessary condition, not a proof of cancellation (which this twisted formulation cannot give), but it brings within computational reach …". Or keep "not yet" and add "a proof would need the untwisted theory or the injectivity of the twist on this class". The body is consistent as it stands.
