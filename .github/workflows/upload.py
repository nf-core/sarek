"""Collect variant calling VCFs and upload them as a published Zenodo dataset."""

import logging
import os

import requests

logger = logging.getLogger(__name__)

FILENAMES = [
    "deepvariant/NA12878_75M/NA12878_75M.deepvariant.vcf.gz",
    "freebayes/NA12878_75M/NA12878_75M.freebayes.vcf.gz",
    "haplotypecaller/NA12878_75M/NA12878_75M.haplotypecaller.filtered.vcf.gz",
    "strelka/NA12878_75M/NA12878_75M.strelka.variants.vcf.gz",
    "deepvariant/NA12878_200M/NA12878_200M.deepvariant.vcf.gz",
    "freebayes/NA12878_200M/NA12878_200M.freebayes.vcf.gz",
    "haplotypecaller/NA12878_200M/NA12878_200M.haplotypecaller.filtered.vcf.gz",
    "strelka/NA12878_200M/NA12878_200M.strelka.variants.vcf.gz",
]


def main() -> None:
    logging.basicConfig(level=logging.INFO)

    access_token = os.environ["ACCESS_TOKEN"]
    pipeline_version = os.environ["PIPELINE_VERSION"]
    # Override ZENODO_API_URL with https://sandbox.zenodo.org/api for sandbox testing.
    zenodo_api_url = os.environ.get("ZENODO_API_URL", "https://zenodo.org/api").rstrip(
        "/"
    )
    depositions_url = f"{zenodo_api_url}/deposit/depositions"

    with requests.Session() as session:
        session.headers.update({"Authorization": f"Bearer {access_token}"})

        r = session.post(depositions_url, json={}, timeout=60)
        r.raise_for_status()
        deposition = r.json()
        deposition_id = deposition["id"]
        bucket_url = deposition["links"]["bucket"].rstrip("/")
        logger.info(
            "Created empty deposition %s (status %s)", deposition_id, r.status_code
        )

        for rel_path in FILENAMES:
            path = os.path.join("./variant_calling", rel_path)
            with open(path, "rb") as fp:
                r = session.put(
                    f"{bucket_url}/{os.path.basename(rel_path)}", data=fp, timeout=600
                )
                r.raise_for_status()
            logger.info(
                "Uploaded %s (status %s)", os.path.basename(rel_path), r.status_code
            )

        metadata = {
            "metadata": {
                "title": f"WES benchmark results nf-core/sarek v{pipeline_version}",
                "upload_type": "dataset",
                "description": "Variant calling results on benchmarking datasets produced with nf-core/sarek",
                "creators": [
                    {
                        "name": "Garcia, Maxime Ulysse",
                        "affiliation": "Seqera, Barcelona",
                    },
                    {
                        "name": "Hanssen, Friederike",
                        "affiliation": "Quantitative Biology Center, Tuebingen",
                    },
                ],
            }
        }
        r = session.put(f"{depositions_url}/{deposition_id}", json=metadata, timeout=60)
        r.raise_for_status()
        logger.info(
            "Updated metadata for deposition %s (status %s)",
            deposition_id,
            r.status_code,
        )

        r = session.post(
            f"{depositions_url}/{deposition_id}/actions/publish", timeout=60
        )
        r.raise_for_status()
        logger.info("Published deposition %s (status %s)", deposition_id, r.status_code)

    with open("deposition_id.txt", "w", encoding="utf-8") as f:
        f.write(str(deposition_id))


if __name__ == "__main__":
    try:
        main()
    except requests.exceptions.RequestException as e:
        raise SystemExit(e)
