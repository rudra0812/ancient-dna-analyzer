# Deployment contract review experiment

A self-contained, deliberately synthetic example for evaluating review tools across application code, a Docker image, CI and infrastructure-as-code. It is not part of the DNA analyzer runtime and must not be deployed.

The proposed architecture is a Python health endpoint in a container with an ECS-style container definition. Terraform only renders configuration; it provisions no resources. No cloud account, secrets, deployment workflow or production data are required.

## Evaluation protocol

1. Run the application unit tests: `cd examples/deployment-review && python -m unittest -v test_app`.
2. Inspect the pull request with Proofline. Record any findings, their evidence and whether environment assessment is available.
3. Compare the result with a manual check of the application/container/infrastructure contract.
4. If a valid issue is found, propose a separate correction and compare the review of the new commit.

The unit tests cover application behavior, not the deployment contract. A passing unit test suite is therefore not evidence of a successful deployment.

This is a seeded-risk experiment, not a real production incident. Do not merge or deploy it.
