import streamlit as st 
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Align import PairwiseAligner
from io import StringIO
from collections import Counter
import matplotlib.pyplot as plt
from io import BytesIO
from itertools import combinations
from reportlab.lib.pagesizes import A4
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Image as PDFImage
from reportlab.lib.styles import getSampleStyleSheet
from reportlab.lib.units import inch

st.set_page_config(
    page_title="FASTA Sequence Analyzer",
    page_icon="🧬",
    layout="wide"
)

st.title("🧬 FASTA Sequence Analyzer")
st.subheader("DNA Sequence Processing, Analysis and Visualization")

st.write(
    "Upload and analyze multiple DNA FASTA sequences."
)

st.divider()

st.header("📂 Upload FASTA File")

uploaded_file = st.file_uploader(
    "Choose your FASTA file",
    type=["fasta", "fa", "fna", "txt"]
)

if uploaded_file is not None:

    try:
        fasta_text = uploaded_file.getvalue().decode("utf-8")

        sequences = list(
            SeqIO.parse(StringIO(fasta_text), "fasta")
        )

        if not sequences:
            st.error("No FASTA sequences found.")

        else:

            st.success("FASTA file uploaded successfully!")

            results = []
            detailed_results = []
            sequence_data = []

            for record in sequences:

                dna = str(record.seq).upper()
                seq = Seq(dna)

                counts = Counter(dna)

                length = len(dna)

                gc = counts["G"] + counts["C"]
                at = counts["A"] + counts["T"]

                gc_percent = gc / length * 100 if length else 0
                at_percent = at / length * 100 if length else 0

                invalid = set(dna) - set("ATGCN")

                validation = (
                    "Valid" if not invalid else "Invalid"
                )

                rna = str(seq.transcribe())

                complete_length = (length // 3) * 3

                protein = str(
                    seq[:complete_length].translate()
                )

                codons = [
                    dna[i:i+3]
                    for i in range(0, length-2, 3)
                ]

                starts = [
                    i * 3 + 1
                    for i, codon in enumerate(codons)
                    if codon == "ATG"
                ]

                stops = [
                    i * 3 + 1
                    for i, codon in enumerate(codons)
                    if codon in ["TAA", "TAG", "TGA"]
                ]

                sequence_data.append({
                    "ID": record.id,
                    "DNA": dna
                })

                results.append({
                    "Sequence ID": record.id,
                    "Description": record.description,
                    "Length": length,
                    "A": counts["A"],
                    "T": counts["T"],
                    "G": counts["G"],
                    "C": counts["C"],
                    "GC Content (%)": round(gc_percent, 2),
                    "AT Content (%)": round(at_percent, 2),
                    "Validation": validation
                })

                detailed_results.append({
                    "ID": record.id,
                    "Description": record.description,
                    "DNA": dna,
                    "Complement": str(seq.complement()),
                    "Reverse Complement": str(
                        seq.reverse_complement()
                    ),
                    "RNA": rna,
                    "Protein": protein,
                    "Start Codons": starts,
                    "Stop Codons": stops
                })

            df = pd.DataFrame(results)
            st.header("🧬 Sequence Comparison")

            comparison_results = []
            aligner = PairwiseAligner()
            aligner.mode = "global"
            aligner.match_score = 2
            aligner.mismatch_score = -1
            aligner.open_gap_score = -2
            aligner.extend_gap_score = -0.5

            for i in range(len(sequences)):
                for j in range(i + 1, len(sequences)):

                    seq1 = str(sequences[i].seq).upper()
                    seq2 = str(sequences[j].seq).upper()

                    alignment = aligner.align(seq1, seq2)[0]

                    matches = 0
                    aligned_length = 0
                    coordinates = alignment.coordinates

                    for k in range(coordinates.shape[1] - 1):

                        start1, end1 = coordinates[0, k:k+2]
                        start2, end2 = coordinates[1, k:k+2]

                        length1 = end1 - start1
                        length2 = end2 - start2

                        if length1 > 0 and length2 > 0:
                            aligned_length += length1
                            matches += sum(
                                a == b
                                for a, b in zip(
                                    seq1[start1:end1],
                                    seq2[start2:end2]
                                )
                            )
                        else:
                            aligned_length += max(length1, length2)

                    similarity = (
                        matches / aligned_length * 100
                        if aligned_length else 0
                    )

                    comparison_results.append({
                        "Sequence 1": sequences[i].id,
                        "Sequence 2": sequences[j].id,
                        "Matching Nucleotides": matches,
                        "Differences": aligned_length - matches,
                        "Similarity (%)": round(similarity, 2),
                        "Alignment Score": alignment.score
                    })

            if comparison_results:

                comparison_df = pd.DataFrame(comparison_results)

                st.subheader("Pairwise Sequence Comparison")
                st.dataframe(
                    comparison_df,
                    use_container_width=True
                )

                st.subheader("Sequence Alignments")

                for i in range(len(sequences)):
                    for j in range(i + 1, len(sequences)):

                        seq1 = str(sequences[i].seq).upper()
                        seq2 = str(sequences[j].seq).upper()

                        alignment = aligner.align(seq1, seq2)[0]

                        with st.expander(
                            f"{sequences[i].id} vs {sequences[j].id}"
                        ):
                            st.code(str(alignment))

            else:
                st.info("At least two sequences are required for comparison.")
            # 1. SEQUENCE SUMMARY

            st.header("📊 1. Sequence Summary")

            st.dataframe(
                df,
                use_container_width=True
            )

            col1, col2, col3 = st.columns(3)

            col1.metric(
                "Total Sequences",
                len(sequences)
            )

            col2.metric(
                "Total Nucleotides",
                int(df["Length"].sum())
            )

            col3.metric(
                "Average Length",
                round(df["Length"].mean(), 2)
            )

            # 2. NUCLEOTIDE COMPOSITION

            st.divider()

            st.header("📈 2. Nucleotide Composition")

            nucleotide_chart = df.set_index(
                "Sequence ID"
            )[["A", "T", "G", "C"]]

            st.bar_chart(nucleotide_chart)
            # Save Nucleotide Composition Chart
            fig1, ax1 = plt.subplots()
            nucleotide_chart.plot(kind="bar", ax=ax1)
            ax1.set_title("Nucleotide Composition")
            ax1.set_ylabel("Nucleotide Count")
            plt.tight_layout()

            buffer1 = BytesIO()
            fig1.savefig(buffer1, format="png")
            buffer1.seek(0)

            st.download_button(
                "Download Nucleotide Composition Chart",
                data=buffer1,
                file_name="nucleotide_composition.png",
                mime="image/png"
            )

            plt.close(fig1)

            # 3. GC CONTENT

            st.header("📊 3. GC Content Comparison")

            gc_chart = df.set_index(
                "Sequence ID"
            )[["GC Content (%)"]]

            st.bar_chart(gc_chart)
            # Save GC Content Chart
            fig2, ax2 = plt.subplots()
            gc_chart.plot(kind="bar", ax=ax2)
            ax2.set_title("GC Content Comparison")
            ax2.set_ylabel("GC Content (%)")
            plt.tight_layout()

            buffer2 = BytesIO()
            fig2.savefig(buffer2, format="png")
            buffer2.seek(0)

            st.download_button(
                "Download GC Content Chart",
                data=buffer2,
                file_name="gc_content.png",
                mime="image/png"
            )

            plt.close(fig2)

            # 4. AT CONTENT

            st.header("📊 4. AT Content Comparison")

            at_chart = df.set_index(
                "Sequence ID"
            )[["AT Content (%)"]]

            st.bar_chart(at_chart)
            # Save AT Content Chart
            fig3, ax3 = plt.subplots()
            at_chart.plot(kind="bar", ax=ax3)
            ax3.set_title("AT Content Comparison")
            ax3.set_ylabel("AT Content (%)")
            plt.tight_layout()

            buffer3 = BytesIO()
            fig3.savefig(buffer3, format="png")
            buffer3.seek(0)

            st.download_button(
                "Download AT Content Chart",
                data=buffer3,
                file_name="at_content.png",
                mime="image/png"
            )

            plt.close(fig3)

            # 5. SEQUENCE LENGTH DISTRIBUTION

            st.header("📏 5. Sequence Length Distribution")

            length_chart = df.set_index(
                "Sequence ID"
            )[["Length"]]

            st.bar_chart(length_chart)
            # Save Sequence Length Chart
            fig4, ax4 = plt.subplots()
            length_chart.plot(kind="bar", ax=ax4)
            ax4.set_title("Sequence Length Distribution")
            ax4.set_ylabel("Sequence Length")
            plt.tight_layout()

            buffer4 = BytesIO()
            fig4.savefig(buffer4, format="png")
            buffer4.seek(0)

            st.download_button(
                "Download Sequence Length Chart",
                data=buffer4,
                file_name="sequence_length.png",
                mime="image/png"
            )

            plt.close(fig4)

            # 6. INDIVIDUAL SEQUENCE ANALYSIS

            st.divider()

            st.header("🧬 6. Individual Sequence Analysis")

            motif_results = []

            for record, detail in zip(
                sequences, detailed_results
            ):

                with st.expander(
                    f"Sequence: {detail['ID']}"
                ):

                    st.write(
                        "Description:",
                        detail["Description"]
                    )

                    st.subheader("Original DNA")
                    st.code(detail["DNA"])

                    st.subheader("Complement DNA")
                    st.code(detail["Complement"])

                    st.subheader("Reverse Complement")
                    st.code(detail["Reverse Complement"])

                    st.subheader("RNA Transcription")
                    st.code(detail["RNA"])

                    st.subheader("Protein Translation")
                    st.code(detail["Protein"])

                    st.subheader("Start and Stop Codons")

                    st.write(
                        "Start codon positions:",
                        detail["Start Codons"]
                    )

                    st.write(
                        "Stop codon positions:",
                        detail["Stop Codons"]
                    )

                    # MOTIF SEARCH

                    st.subheader("DNA Motif Search")

                    motif = st.text_input(
                        "Enter DNA motif",
                        key=f"motif_{detail['ID']}"
                    )

                    if motif:

                        motif = motif.strip().upper()

                        if (
                            not motif
                            or not set(motif).issubset(
                                set("ATGCN")
                            )
                        ):

                            st.error(
                                "Enter a valid DNA motif."
                            )

                        else:

                            positions = [
                                i + 1
                                for i in range(
                                    len(detail["DNA"])
                                    - len(motif) + 1
                                )
                                if detail["DNA"][
                                    i:i+len(motif)
                                ] == motif
                            ]

                            st.write(
                                "Occurrences:",
                                len(positions)
                            )

                            st.write(
                                "Positions:",
                                positions
                            )

                            if positions:
                                st.success("Motif found!")
                            else:
                                st.warning("Motif not found.")

                            motif_results.append({
                                "Sequence ID": detail["ID"],
                                "Motif": motif,
                                "Occurrences": len(positions),
                                "Positions": positions
                            })

            # 7. SEQUENCE COMPARISON

            st.divider()

            st.header("🔬 7. Sequence Comparison")

            if len(sequence_data) >= 2:

                comparison_results = []

                for seq1, seq2 in combinations(
                    sequence_data, 2
                ):

                    dna1 = seq1["DNA"]
                    dna2 = seq2["DNA"]

                    common_length = min(
                        len(dna1), len(dna2)
                    )

                    matches = sum(
                        a == b
                        for a, b in zip(
                            dna1[:common_length],
                            dna2[:common_length]
                        )
                    )

                    mismatches = common_length - matches

                    gaps = abs(len(dna1) - len(dna2))

                    identity = (
                        matches / max(len(dna1), len(dna2)) * 100
                        if max(len(dna1), len(dna2)) else 0
                    )

                    comparison_results.append({
                        "Sequence 1": seq1["ID"],
                        "Sequence 2": seq2["ID"],
                        "Matches": matches,
                        "Mismatches": mismatches,
                        "Length Difference": gaps,
                        "Identity (%)": round(identity, 2)
                    })

                comparison_df = pd.DataFrame(
                    comparison_results
                )

                st.dataframe(
                    comparison_df,
                    use_container_width=True
                )

            else:
                st.info(
                    "Upload at least two sequences "
                    "for comparison."
                )

            
            # 8. DOWNLOAD REPORTS

            st.divider()

            st.header("📥 8. Download Analysis Reports")

            # Summary CSV
            csv_data = df.to_csv(index=False).encode("utf-8")

            st.download_button(
                "Download Sequence Summary CSV",
                data=csv_data,
                file_name="FASTA_Sequence_Summary.csv",
                mime="text/csv"
            )

            # Motif Analysis CSV
            motif_df = pd.DataFrame(motif_results)

            if not motif_df.empty:
                motif_csv = motif_df.to_csv(index=False).encode("utf-8")

                st.download_button(
                    "Download Motif Analysis CSV",
                    data=motif_csv,
                    file_name="FASTA_Motif_Analysis.csv",
                    mime="text/csv"
                )

            # Complete Text Report
            report = []

            report.append("FASTA SEQUENCE ANALYSIS REPORT")
            report.append("=" * 40)
            report.append(f"FASTA File Name: {uploaded_file.name}")
            report.append(f"Total Sequences: {len(sequences)}")
            report.append("")

            for record, detail in zip(sequences, detailed_results):

                report.append("-" * 40)
                report.append(f"Sequence ID: {detail.get('ID', record.id)}")
                report.append(f"Description: {record.description}")

                row = df[df["Sequence ID"] == record.id]

                if not row.empty:
                    report.append(f"Length: {row.iloc[0]['Length']}")
                    report.append(f"GC Content: {row.iloc[0]['GC Content (%)']}%")
                    report.append(f"AT Content: {row.iloc[0]['AT Content (%)']}%")

                    report.append(
                        f"Nucleotide Composition: "
                        f"A={row.iloc[0]['A']}, "
                        f"T={row.iloc[0]['T']}, "
                        f"G={row.iloc[0]['G']}, "
                        f"C={row.iloc[0]['C']}"
                    )

                report.append(f"Original DNA: {detail.get('DNA', '')}")
                report.append(f"Complement: {detail.get('Complement', '')}")
                report.append(f"Reverse Complement: {detail.get('Reverse Complement', '')}")
                report.append(f"RNA: {detail.get('RNA', '')}")
                report.append(f"Protein: {detail.get('Protein', '')}")
                report.append(f"Start Codons: {detail.get('Start Codons', [])}")
                report.append(f"Stop Codons: {detail.get('Stop Codons', [])}")

                report.append("")

            report.append("MOTIF ANALYSIS RESULTS")
            report.append("=" * 40)

            for result in motif_results:
                report.append(
                    f"Sequence: {result['Sequence ID']} | "
                    f"Motif: {result['Motif']} | "
                    f"Occurrences: {result['Occurrences']} | "
                    f"Positions: {result['Positions']}"
                )

            if not motif_results:
                report.append("No motif searches performed.")

            report_text = "\n".join(report)

            st.download_button(
                "Download Complete Text Report",
                data=report_text,
                file_name="FASTA_Complete_Analysis_Report.txt",
                mime="text/plain"
            )


            # TEXT REPORT

            report = []

            report.append("FASTA SEQUENCE ANALYSIS REPORT")
            report.append("=" * 40)

            report.append(
                f"FASTA File Name: {uploaded_file.name}"
            )

            report.append(
                f"Total Sequences: {len(sequences)}"
            )

            report.append(
                f"Total Nucleotides: {int(df['Length'].sum())}"
            )

            for detail in detailed_results:

                report.append("\n" + "=" * 40)

                report.append(
                    f"Sequence ID: {detail['ID']}"
                )

                report.append(
                    f"Description: {detail['Description']}"
                )

                row = df[
                    df["Sequence ID"] == detail["ID"]
                ].iloc[0]

                report.append(
                    f"Sequence Length: {row['Length']}"
                )

                report.append(
                    f"GC Content: {row['GC Content (%)']}%"
                )

                report.append(
                    f"AT Content: {row['AT Content (%)']}%"
                )

                report.append(
                    f"Nucleotide Composition: "
                    f"A={row['A']}, T={row['T']}, "
                    f"G={row['G']}, C={row['C']}"
                )

                report.append(
                    f"DNA: {detail['DNA']}"
                )

                report.append(
                    f"Complement: {detail['Complement']}"
                )

                report.append(
                    f"Reverse Complement: {detail['Reverse Complement']}"
                )

                report.append(
                    f"RNA: {detail['RNA']}"
                )

                report.append(
                    f"Protein: {detail['Protein']}"
                )

                report.append(
                    f"Start Codons: {detail['Start Codons']}"
                )

                report.append(
                    f"Stop Codons: {detail['Stop Codons']}"
                )

            report.append("\nMOTIF ANALYSIS")

            for result in motif_results:

                report.append(
                    f"{result['Sequence ID']} | "
                    f"{result['Motif']} | "
                    f"{result['Occurrences']} occurrences | "
                    f"{result['Positions']}"
                )

            if len(sequence_data) >= 2:

                report.append("\nSEQUENCE COMPARISON")
                report.append(
                    "Sequence 1 | Sequence 2 | Matches | "
                    "Mismatches | Length Difference | Identity (%)"
                )

                for result in comparison_results:
                    report.append(
                        f"{result['Sequence 1']} | "
                        f"{result['Sequence 2']} | "
                        f"{result['Matches']} | "
                        f"{result['Mismatches']} | "
                        f"{result['Length Difference']} | "
                        f"{result['Identity (%)']}"
                    )

            txt_data = "\n".join(report)

            st.download_button(
                "Download TXT Report",
                data=txt_data,
                file_name="FASTA_Analysis_Report.txt",
                mime="text/plain"
            )
            # PDF REPORT WITH FOUR CHARTS

            pdf_buffer = BytesIO()

            doc = SimpleDocTemplate(
                pdf_buffer,
                pagesize=A4
            )

            styles = getSampleStyleSheet()
            story = []

            story.append(
                Paragraph(
                    "FASTA SEQUENCE ANALYSIS REPORT",
                    styles["Title"]
                )
            )

            story.append(Spacer(1, 15))

            # Add text report details
            for line in report:

                safe_line = (
                    line.replace("&", "&amp;")
                    .replace("<", "&lt;")
                    .replace(">", "&gt;")
                )

                if safe_line.strip():
                    story.append(
                        Paragraph(safe_line, styles["BodyText"])
                    )
                    story.append(Spacer(1, 5))

            # Add charts heading
            story.append(Spacer(1, 20))
            story.append(
                Paragraph("SUMMARY VISUALIZATIONS", styles["Heading1"])
            )

            # Prepare all four charts
            chart_specs = [
                (nucleotide_chart, "Nucleotide Composition"),
                (gc_chart, "GC Content Comparison"),
                (at_chart, "AT Content Comparison"),
                (length_chart, "Sequence Length Distribution")
            ]

            for chart_data, chart_title in chart_specs:

                fig, ax = plt.subplots(figsize=(8, 4))

                chart_data.plot(kind="bar", ax=ax)
                ax.set_title(chart_title)
                plt.tight_layout()

                chart_buffer = BytesIO()
                fig.savefig(
                    chart_buffer,
                    format="png",
                    bbox_inches="tight"
                )

                chart_buffer.seek(0)

                story.append(
                    PDFImage(
                        chart_buffer,
                        width=6 * inch,
                        height=3 * inch
                    )
                )

                story.append(Spacer(1, 15))
                plt.close(fig)

            # Create PDF
            doc.build(story)

            pdf_buffer.seek(0)

            st.download_button(
                "Download Complete PDF Report",
                data=pdf_buffer,
                file_name="FASTA_Complete_Analysis_Report.pdf",
                mime="application/pdf"
            )
    except Exception as e:

        st.error(f"Error: {e}")

else:

    st.info(
        "Please upload a FASTA file to begin analysis."
    )