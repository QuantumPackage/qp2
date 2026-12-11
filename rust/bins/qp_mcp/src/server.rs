//! The MCP transport: `rmcp` over stdio.
//!
//! The server owns an [`Env`] and the two gate flags and does nothing else:
//! `tools/list` is rendered from [`qp_mcp_core::tools::TOOLS`], and
//! `tools/call` forwards to [`qp_mcp_core::tools::dispatch`] on the blocking
//! pool (a tool reads files, or starts a Python index search, so it must not
//! stall the protocol task).
//!
//! A tool failure is a **tool-level error** (`isError: true` with a
//! `{"code", "message"}` body), not a JSON-RPC error: the caller has to be
//! able to read why `qp_get` refused, and clients render protocol errors
//! opaquely. Only a dispatch panic becomes an internal error.

use std::sync::Arc;

use qp_mcp_core::read::Gates;
use qp_mcp_core::{Env, Error, Result, VERSION, tools};
use rmcp::model::{
    CallToolRequestParams, CallToolResponse, CallToolResult, ContentBlock, Implementation,
    JsonObject, ListToolsResult, PaginatedRequestParams, ServerCapabilities, ServerConfig,
    Tool as McpTool,
};
use rmcp::service::{RequestContext, RoleServer};
use rmcp::{ErrorData as McpError, ServerHandler, ServiceExt};
use serde_json::{Value, json};

/// Serve the tool surface over stdio until the client closes the stream.
///
/// # Errors
///
/// [`Error::Transport`] when the runtime, the transport or the protocol
/// handshake fails.
pub fn serve(env: Env, gates: Gates) -> Result<std::process::ExitCode> {
    let runtime = tokio::runtime::Builder::new_multi_thread()
        .enable_all()
        .build()
        .map_err(|error| Error::Transport(format!("cannot start the runtime: {error}")))?;
    runtime.block_on(serve_async(env, gates))?;
    Ok(std::process::ExitCode::SUCCESS)
}

/// The async half of [`serve`].
async fn serve_async(env: Env, gates: Gates) -> Result<()> {
    let service = QpServer {
        env: Arc::new(env),
        gates,
    }
    .serve(rmcp::transport::stdio())
    .await
    .map_err(|error| Error::Transport(format!("the MCP handshake failed: {error}")))?;
    service
        .waiting()
        .await
        .map_err(|error| Error::Transport(format!("the MCP session failed: {error}")))?;
    Ok(())
}

/// The handler: one environment, two gates, no state of its own.
#[derive(Debug, Clone)]
struct QpServer {
    /// The tree being served.
    env: Arc<Env>,
    /// The gates the command line opened.
    gates: Gates,
}

impl ServerHandler for QpServer {
    fn get_info(&self) -> ServerConfig {
        ServerConfig::new(ServerCapabilities::builder().enable_tools().build())
            .with_server_info(Implementation::new("qp_mcp", VERSION))
            .with_instructions(tools::INSTRUCTIONS)
    }

    async fn list_tools(
        &self,
        _request: Option<PaginatedRequestParams>,
        _context: RequestContext<RoleServer>,
    ) -> std::result::Result<ListToolsResult, McpError> {
        let listed = tools::TOOLS.iter().map(mcp_tool).collect();
        Ok(ListToolsResult::with_all_items(listed))
    }

    async fn call_tool(
        &self,
        request: CallToolRequestParams,
        _context: RequestContext<RoleServer>,
    ) -> std::result::Result<CallToolResponse, McpError> {
        let name = request.name.to_string();
        let args = request
            .arguments
            .map_or_else(|| Value::Object(JsonObject::default()), Value::Object);
        let env = Arc::clone(&self.env);
        let gates = self.gates;
        let outcome =
            tokio::task::spawn_blocking(move || tools::dispatch(&env, gates, &name, &args)).await;
        let result = match outcome {
            Ok(Ok(value)) => success(value),
            Ok(Err(error)) => failure(&error),
            Err(error) => CallToolResult::structured_error(json!({
                "code": "internal_error",
                "message": format!("the tool task failed: {error}"),
            })),
        };
        Ok(CallToolResponse::Complete(result))
    }
}

/// One entry of `tools/list`, from the core table.
fn mcp_tool(tool: &'static tools::Tool) -> McpTool {
    let schema: JsonObject =
        serde_json::from_str(tool.schema).expect("the embedded schemas are JSON");
    McpTool::new(tool.name, tool.description, schema)
}

/// A successful answer: the JSON value, structured for clients that read it
/// and pretty-printed as text for the others.
fn success(value: Value) -> CallToolResult {
    let mut result = CallToolResult::structured(value);
    if let Some(content) = result.content.first_mut() {
        let text = serde_json::to_string_pretty(&result.structured_content)
            .unwrap_or_else(|_| "{}".to_string());
        *content = ContentBlock::text(text);
    }
    result
}

/// A tool-level failure: the machine code and the message, which is what
/// `qp_get`'s refusals have to say.
fn failure(error: &Error) -> CallToolResult {
    CallToolResult::structured_error(json!({
        "code": error.code(),
        "message": error.to_string(),
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every schema of the table parses into the wire type, and the name is
    /// the one the table declares.
    #[test]
    fn tools_convert() {
        for tool in tools::TOOLS {
            let converted = mcp_tool(tool);
            assert_eq!(converted.name, tool.name);
            assert_eq!(converted.input_schema["type"], "object");
        }
    }

    /// A failure is readable: the code is the machine code, the message is the
    /// reference text.
    #[test]
    fn failures_carry_code_and_message() {
        let error = Error::EzfioMissing {
            path: std::path::PathBuf::from("/tmp/nope.ezfio"),
        };
        let result = failure(&error);
        assert_eq!(result.is_error, Some(true));
        let body = result.structured_content.expect("structured");
        assert_eq!(body["code"], "ezfio_missing");
        assert!(
            body["message"]
                .as_str()
                .expect("message")
                .contains("the EZFIO directory does not exist")
        );
    }

    /// A success is structured and the text mirror is the pretty form.
    #[test]
    fn successes_are_structured_and_pretty() {
        let result = success(json!({"value": 1}));
        assert_eq!(result.is_error, Some(false));
        match &result.content[0] {
            ContentBlock::Text(text) => assert_eq!(text.text, "{\n  \"value\": 1\n}"),
            other => panic!("unexpected content {other:?}"),
        }
    }
}
