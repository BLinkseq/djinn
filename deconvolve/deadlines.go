package deconvolve

// ── the deadline list (a heap) ────────────────────────────────────────────────
//
// The problem: a barcode's molecule is only finished once we know no more of its reads are
// coming, and we can only know that by noticing that the file has moved far past it. Waiting
// until the end of the chromosome would mean holding every barcode in memory the whole time.
//
// The idea: keep a to-do list of barcodes, ordered by "whose most recent read ended furthest
// to the left". That barcode is the one closest to being finished. Each time we move to a new
// read, we only need to look at the top of the list: if the file has moved more than
// `distance` bases past the top barcode's last read, its molecule is complete (any later read
// would have been too far away to join it anyway), so we report it, drop it from memory, and
// check the next barcode on the list. If the top barcode is not overdue, none of the others
// are either, because the list is ordered, so we stop looking immediately.
//
// A "heap" is the standard tool for such a list: it always hands back the smallest item
// first, and adding or removing an item is quick (it does not re-sort everything). It is written
// out here instead of using container/heap, which allocates on every push and pop because each
// entry has to be boxed in an interface.
//
// One subtlety: when a barcode gets another read, its position in the list should change, but
// a heap cannot cheaply edit an item in the middle. So we do not edit: we add a new entry
// with the barcode's new position and leave the old entry where it is. The old entry is now
// "stale" (out of date). When a stale entry reaches the top, we notice it no longer matches
// the barcode's real position and simply throw it away. This trick is called lazy deletion.

// evictEntry is one line on the deadline list: a barcode and where its latest read ended
// at the moment the line was written.
type evictEntry struct {
	end int
	bx  string
}

// evictHeap is the deadline list. It lists the entries in an order where the entry with the
// smallest `end` (the one furthest left) is always first.
type evictHeap []evictEntry

// Less says which of two entries goes first: the one whose read ended further left. If they
// tie, the barcode name breaks the tie, so the order is always predictable.
func (h evictHeap) Less(i, j int) bool {
	return h[i].end < h[j].end || (h[i].end == h[j].end && h[i].bx < h[j].bx)
}

func (h evictHeap) Swap(i, j int) { h[i], h[j] = h[j], h[i] } // exchange two entries' places

// push puts e at the end, then moves it up until its parent goes before it.
func (h *evictHeap) push(e evictEntry) {
	*h = append(*h, e)
	s := *h
	for i := len(s) - 1; i > 0; {
		parent := (i - 1) / 2
		if !s.Less(i, parent) {
			break
		}
		s.Swap(i, parent)
		i = parent
	}
}

// pop removes and returns the first entry. The last entry takes its place and moves down until
// both of its children go after it. The list must not be empty.
func (h *evictHeap) pop() evictEntry {
	s := *h
	n := len(s) - 1
	top := s[0]
	s[0] = s[n]
	s = s[:n]
	for i := 0; ; {
		child := 2*i + 1
		if child >= n {
			break
		}
		if child+1 < n && s.Less(child+1, child) {
			child++
		}
		if !s.Less(child, i) {
			break
		}
		s.Swap(i, child)
		i = child
	}
	*h = s
	return top
}
