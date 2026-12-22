from __future__ import annotations

import argparse
import datetime as dt
import json
import pathlib
import re
import sys
import uuid
from importlib import metadata

SPDX_VERSION = "SPDX-2.3"
DATA_LICENSE = "CC0-1.0"
NOASSERTION = "NOASSERTION"
TOOL = "sqsgenerator-generate-sbom"


def iso_now() -> str:
    return dt.datetime.now(dt.UTC).strftime("%Y-%m-%dT%H:%M:%SZ")


def sanitize(value: str) -> str:
    return re.sub(r"[^a-zA-Z0-9.\-]+", "-", value).strip("-") or "unknown"


def read_json(path: pathlib.Path) -> dict:
    with path.open(encoding="utf-8") as handle:
        return json.load(handle)


def vcpkg_documents(installed: pathlib.Path, triplet: str | None) -> list[pathlib.Path]:
    pattern = (
        f"{triplet}/share/*/vcpkg.spdx.json" if triplet else "*/share/*/vcpkg.spdx.json"
    )
    return sorted(installed.glob(pattern))


def primary_package(document: dict) -> dict | None:
    packages = document.get("packages", [])
    described = set(document.get("documentDescribes", []))
    for package in packages:
        if package.get("SPDXID") == "SPDXRef-port":
            return package
    for package in packages:
        if package.get("SPDXID") in described:
            return package
    return packages[0] if packages else None


def component_from_package(package: dict, spdx_id: str) -> dict:
    component = {
        "SPDXID": spdx_id,
        "name": package.get("name", NOASSERTION),
        "versionInfo": package.get("versionInfo", NOASSERTION),
        "downloadLocation": package.get("downloadLocation", NOASSERTION),
        "licenseConcluded": package.get("licenseConcluded", NOASSERTION),
        "licenseDeclared": package.get("licenseDeclared", NOASSERTION),
        "supplier": package.get("supplier", NOASSERTION),
        "copyrightText": package.get("copyrightText", NOASSERTION),
    }
    if package.get("externalRefs"):
        component["externalRefs"] = package["externalRefs"]
    return component


def collect_native(documents: list[pathlib.Path]) -> list[dict]:
    seen: set[tuple[str, str]] = set()
    components: list[dict] = []
    for path in documents:
        package = primary_package(read_json(path))
        if package is None:
            continue
        name = package.get("name")
        version = package.get("versionInfo", NOASSERTION)
        if not name or (name, version) in seen:
            continue
        seen.add((name, version))
        spdx_id = f"SPDXRef-Package-native-{len(components)}-{sanitize(name)}"
        components.append(component_from_package(package, spdx_id))
    return components


def collect_python(names: list[str]) -> list[dict]:
    components: list[dict] = []
    for name in names:
        try:
            version = metadata.version(name)
        except metadata.PackageNotFoundError:
            version = NOASSERTION
        locator = (
            f"pkg:pypi/{name}@{version}"
            if version != NOASSERTION
            else f"pkg:pypi/{name}"
        )
        components.append(
            {
                "SPDXID": f"SPDXRef-Package-python-{sanitize(name)}",
                "name": name,
                "versionInfo": version,
                "downloadLocation": NOASSERTION,
                "licenseConcluded": NOASSERTION,
                "licenseDeclared": NOASSERTION,
                "externalRefs": [
                    {
                        "referenceCategory": "PACKAGE-MANAGER",
                        "referenceType": "purl",
                        "referenceLocator": locator,
                    }
                ],
            }
        )
    return components


def root_component(
    name: str, version: str, license_expression: str | None, supplier: str | None
) -> dict:
    component = {
        "SPDXID": "SPDXRef-Package-root",
        "name": name,
        "versionInfo": version,
        "downloadLocation": NOASSERTION,
        "licenseConcluded": license_expression or NOASSERTION,
        "licenseDeclared": license_expression or NOASSERTION,
        "supplier": f"Organization: {supplier}" if supplier else NOASSERTION,
        "externalRefs": [
            {
                "referenceCategory": "PACKAGE-MANAGER",
                "referenceType": "purl",
                "referenceLocator": f"pkg:pypi/{name}@{version}",
            }
        ],
    }
    return component


def build_document(
    args: argparse.Namespace, native: list[dict], python: list[dict]
) -> dict:
    root = root_component(args.name, args.version, args.license, args.supplier)
    components = native + python
    relationships = [
        {
            "spdxElementId": "SPDXRef-DOCUMENT",
            "relationshipType": "DESCRIBES",
            "relatedSpdxElement": root["SPDXID"],
        }
    ]
    for component in components:
        relationships.append(
            {
                "spdxElementId": root["SPDXID"],
                "relationshipType": "DEPENDS_ON",
                "relatedSpdxElement": component["SPDXID"],
            }
        )
    namespace = (
        args.namespace
        or f"https://spdx.org/spdxdocs/{sanitize(args.name)}-{args.version}-{uuid.uuid4()}"
    )
    return {
        "spdxVersion": SPDX_VERSION,
        "dataLicense": DATA_LICENSE,
        "SPDXID": "SPDXRef-DOCUMENT",
        "name": f"{args.name}-{args.version}",
        "documentNamespace": namespace,
        "creationInfo": {"created": iso_now(), "creators": [f"Tool: {TOOL}"]},
        "packages": [root, *components],
        "relationships": relationships,
    }


def parse_args(argv: list[str]) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Merge vcpkg and Python SPDX components into one SBOM."
    )
    parser.add_argument("--name", required=True)
    parser.add_argument("--version", required=True)
    parser.add_argument("--output", required=True, type=pathlib.Path)
    parser.add_argument("--vcpkg-installed", type=pathlib.Path, default=None)
    parser.add_argument("--triplet", default=None)
    parser.add_argument("--license", default=None)
    parser.add_argument("--supplier", default=None)
    parser.add_argument("--namespace", default=None)
    parser.add_argument(
        "--python-package", action="append", default=[], dest="python_packages"
    )
    return parser.parse_args(argv)


def main(argv: list[str]) -> int:
    args = parse_args(argv)

    documents: list[pathlib.Path] = []
    if args.vcpkg_installed is not None and args.vcpkg_installed.is_dir():
        documents = vcpkg_documents(args.vcpkg_installed, args.triplet)
        if not documents:
            print(
                f"warning: no vcpkg SPDX files under {args.vcpkg_installed}",
                file=sys.stderr,
            )
    elif args.vcpkg_installed is not None:
        print(
            f"warning: vcpkg installed dir not found: {args.vcpkg_installed}",
            file=sys.stderr,
        )

    document = build_document(
        args, collect_native(documents), collect_python(args.python_packages)
    )

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(document, indent=2), encoding="utf-8")
    print(f"wrote SBOM with {len(document['packages'])} packages to {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
