package fastq

import (
	"github.com/biogo/hts/sam"
	"github.com/shenwei356/xopen"
)

var BGZFlevel int = 4

type FastqWriter struct {
	writer *xopen.Writer
	dir    string
}

// Opens a multithreaded BGZF writer via xopen, with a preset compression level (4).
func OpenFqBgzfWriter(filename string, threads int) (*xopen.Writer, error) {
	f, err := xopen.WopenWithOptions(filename, xopen.WriterOptions{
		Format:  xopen.FormatBGZF,
		Level:   &BGZFlevel,
		Threads: threads,
	})
	if err != nil {
		return nil, err
	}
	return f, nil
}

// this is the wrapper for BAM-to-FQ writer
func NewFastqWriter(path string, readnum string, level, threads int) (*FastqWriter, error) {
	outfq, err := xopen.WopenWithOptions(path, xopen.WriterOptions{
		Format:  xopen.FormatBGZF,
		Level:   &BGZFlevel,
		Threads: threads,
	})
	if err != nil {
		return nil, err
	}
	return &FastqWriter{
		writer: outfq,
		dir:    readnum,
	}, nil
}

func (fw *FastqWriter) Close() error {
	if err := fw.writer.Close(); err != nil {
		return err
	}
	return nil
}

// writeRecord writes a single FASTQ record directly into the bufio buffer.
// qual is raw Phred scores (0-40) as stored in sam.Record — +33 applied inline.
// bufio only flushes to pgzip when its 1MB buffer is full, so no intermediate
// per-record copy is needed.
func (fw *FastqWriter) WriteRecord(name string, auxFields sam.AuxFields, seq []byte, qual []uint8) error {
	if err := fw.writer.WriteByte('@'); err != nil {
		return err
	}
	if _, err := fw.writer.WriteString(name); err != nil {
		return err
	}
	if _, err := fw.writer.WriteString(fw.dir); err != nil {
		return err
	}
	for _, aux := range auxFields {
		if err := fw.writer.WriteByte('\t'); err != nil {
			return err
		}
		// aux is the raw binary-encoded field (2-byte tag + type + value,
		// no separators); the FASTQ header is text, so it needs the
		// "TAG:TYPE:VALUE" rendering, not the packed bytes.
		// Z (string) tags, BX among them, are written straight from their bytes: String() allocates.
		if aux[2] == 'Z' {
			fw.writer.Write(aux[:2])
			fw.writer.WriteString(":Z:")
			if _, err := fw.writer.Write(aux[3:]); err != nil { // bufio errors are sticky
				return err
			}
		} else if _, err := fw.writer.WriteString(aux.String()); err != nil {
			return err
		}
	}
	if err := fw.writer.WriteByte('\n'); err != nil {
		return err
	}
	if _, err := fw.writer.Write(seq); err != nil {
		return err
	}

	if _, err := fw.writer.WriteString("\n+\n"); err != nil {
		return err
	}

	// Encode into the writer's free buffer space: much cheaper than a WriteByte per base.
	buf := fw.writer.AvailableBuffer()
	for _, q := range qual {
		buf = append(buf, q+33)
	}
	if _, err := fw.writer.Write(buf); err != nil {
		return err
	}
	return fw.writer.WriteByte('\n')
}
