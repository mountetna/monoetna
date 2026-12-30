import React, {useState, useEffect, useCallback, useReducer} from 'react';
import { copyText, pasteText } from 'etna-js/utils/copy';
import { json_get, json_post } from 'etna-js/utils/fetch';
import { capitalize, jsonFormat } from 'etna-js/utils/format';
import { magmaPath } from 'etna-js/api/magma_api';

import { isCounterToken, isSepToken, isRuleToken } from '../utils/rules';

import {makeStyles, withStyles} from '@material-ui/core/styles';
import Typography from '@material-ui/core/Typography';
import Grid from '@material-ui/core/Grid';
import Button from '@material-ui/core/Button';
import Paper from '@material-ui/core/Paper';
import TextField from '@material-ui/core/TextField';
import FormControl from '@material-ui/core/FormControl';
import Select from '@material-ui/core/Select';
import Dialog from '@material-ui/core/Dialog';
import DialogActions from '@material-ui/core/DialogActions';
import DialogContent from '@material-ui/core/DialogContent';
import DialogContentText from '@material-ui/core/DialogContentText';
import DialogTitle from '@material-ui/core/DialogTitle';
import Menu from '@material-ui/core/Menu';
import MenuItem from '@material-ui/core/MenuItem';
import Tooltip from '@material-ui/core/Tooltip';
import IconButton from '@material-ui/core/IconButton';

import HistoryIcon from '@material-ui/icons/HistoryRounded';
import AddIcon from '@material-ui/icons/Add';
import EditIcon from '@material-ui/icons/Edit';
import ClearIcon from '@material-ui/icons/Clear';
import CodeIcon from '@material-ui/icons/Code';
import AutorenewIcon from '@material-ui/icons/Autorenew';

import Card from '@material-ui/core/Card';
import CardActionArea from '@material-ui/core/CardActionArea';
import CardActions from '@material-ui/core/CardActions';
import CardContent from '@material-ui/core/CardContent';
import CardHeader from '@material-ui/core/CardHeader';

import ProjectHeader from 'etna-js/components/project-header';
import RevisionHistory from 'etna-js/components/revision-history';
import { AddDialog, AddDialogButton } from 'etna-js/components/add-dialog';

import RuleScript from './rule-script';
import GnomonToolbar from './gnomon-toolbar';

const upcase = v => v.replace(/[^A-Za-z0-9_]/g, '').toUpperCase();

const DEFAULT_STATE = {
  'rules': { },
  'synonyms': [],
  'tokens': {
    'SEP': {
      'name': 'SEP',
      'label': 'separator',
      'values': {
        '-': '# Separator'
      }
    },
  }
};

const removeRule = (rules, name) => {
  const { [name]: _, ...other_rules } = rules;

  return other_rules;
};

const removeToken = (tokens, name) => {
  const { [name]: _, ...other_tokens } = tokens;

  return other_tokens;
};

const removeSynFromSet = (state, action) => {
  const synonyms = state.synonyms || [];
  const update_set = [
    ...synonyms[action.pos].slice(0, action.ind),
    ...synonyms[action.pos].slice(action.ind+1)
  ];

  return [
    ...synonyms.slice(0,action.pos),
    ...update_set.length > 0 ? [ update_set ] : [],
    ...synonyms.slice(action.pos+1)
  ];
};

const addSynToSet = (state, action) => {
  const synonyms = state.synonyms || [];
  const update_set = [
    ...synonyms[action.pos].slice(0, action.ind),
    ...synonyms[action.pos].slice(action.ind+1)
  ];

  return [
    ...synonyms.slice(0,action.pos),
    [ ...synonyms[action.pos], action.token_name ],
    ...synonyms.slice(action.pos+1)
  ];
};

const reducer = (state, action) => {
  switch(action.type) {
    case 'SET':
      return action.state;
    case 'REMOVE_SYN_FROM_SET':
      return { ...state, synonyms: removeSynFromSet(state, action) };
    case 'ADD_SYN_TO_SET':
      return { ...state, synonyms: addSynToSet(state, action) };
    case 'ADD_SYNONYM_SET':
      return { ...state, synonyms: [ ...(state.synonyms || []), action.set ] };
    case 'ADD_RULE':
      return { ...state, rules: { ...state.rules, [action.name] : action.rule } };
    case 'ADD_TOKEN':
      return { ...state, tokens: { ...state.tokens, [action.token.name] : action.token } };
    case 'UPDATE_TOKEN':
      return (state =>{
        const { [action.token.name]: _, ...newTokens } = state.tokens;
        return { ...state, tokens: { ...newTokens, [action.token.newName] : { ...action.token, name: action.token.newName } } }
      })(state);
    case 'ADD_TOKEN_VALUE':
      return {
        ...state,
        tokens: {
          ...state.tokens,
          [action.name] : {
            ...state.tokens[action.name],
            values: {
              ...state.tokens[action.name].values,
              [ action.value ] : action.description
            }
          },
        }
      };
    case 'UPDATE_TOKEN_VALUE':
      return (state => {
        const { [ action.value ]: _, ...other_values } = state.tokens[action.name].values;
        return {
          ...state,
          tokens: {
            ...state.tokens,
            [action.name] : {
              ...state.tokens[action.name],
              values: {
                ...other_values,
                [ action.newValue ] : action.description
              }
            },
          }
        };
      })(state);
    case 'REMOVE_RULE':
      return { ...state, rules: removeRule(state.rules, action.name) };
    case 'REMOVE_TOKEN':
      return { ...state, tokens: removeToken(state.tokens, action.name) };
    default:
      return state;
  };
};

const useStyles = makeStyles((theme) => ({
  header: {
    borderBottom: '1px solid #ccc'
  },
  buttons: {
    '& > *': {
      margin: '0px 5px'
    },
    marginLeft: '40px',
    justifyContent: 'space-between',
    width: 'auto',
    flex: '1 1 auto'
  },
  token: {
    borderBottom: '1px solid #eee',
    padding: '10px 0px'
  },
  rule: {
    borderBottom: '1px solid #eee',
    padding: '10px 0px'
  },
  row: {
    flex: '60px'
  },
  rows: {
    flex: '1 1 auto'
  },
  rule_editor: {
    margin: '10px',
    overflow: 'hidden',
    border: '1px solid #ccc',
    display: 'flex',
    flexDirection: 'column'
  },
  value: {
  },
  noprint: {
    '@media print': {
      display: 'none'
    }
  },
  strikeout: {
    '&:hover': {
      textDecoration: 'line-through',
      cursor: 'pointer',
      background: '#eee'
    }
  },
  overlay: {
    position: 'relative',
    '&:hover': {
      background: '#eee',
      '& $overlay_buttons': {
        display: 'block'
      }

    }
  },
  overlay_buttons: {
    cursor: 'pointer',
    display: 'none'
  },
  loadingIcon: {
    'animation': '$spin 4s linear infinite'
  },
  '@keyframes spin': {
      '100%': {
          '-webkit-transform': 'rotate(360deg)',
          'transform': 'rotate(360deg)',
      }
  },
}));

const Synonym = ({set, pos, dispatch}) => {
  const classes = useStyles();

  return <Grid container className={classes.token} style={{ gap: '15px' }}>
      {
        set.map(
          (name, ind) => <Grid className={classes.strikeout} onClick={ () => dispatch({ type: 'REMOVE_SYN_FROM_SET', pos, ind }) } key={name} item>
            <Typography>{name}</Typography>
          </Grid>
        )
      }
      <Grid item>
        <AddDialogButton
          buttonClass={classes.noprint}
          buttonText='ADD SYNONYM'>
          <AddDialog
            title='Add a synonym'
            content={`Add a new synonym for ${set.join(', ')}`}
            update={ token_name => dispatch({ type: 'ADD_SYN_TO_SET', pos, token_name }) }
            mask={ upcase }
            placeholders={ [ 'TOKEN_NAME' ] }
          />
        </AddDialogButton>
      </Grid>
  </Grid>;
};

const OverlayButtons = ({modify, remove}) => {
  const classes = useStyles();
  return <Grid className={ classes.overlay_buttons } style={{ position: 'absolute', right: '10px', top: '50%', transform: 'translate(0,-50%)' }}>
    <IconButton onClick={ modify } size="small">
      <EditIcon fontSize="small"/>
    </IconButton>
    <IconButton onClick={ remove } size="small">
      <ClearIcon fontSize="small"/>
    </IconButton>
  </Grid>
}


const TokenValue = ({value,description,dispatch, token}) => {
  const [ open, setOpen ] = useState(false);
  const classes = useStyles();
  return <Grid
    className={`${classes.value} ${classes.overlay}`} container>
    <Grid item xs={4}>{value}</Grid>
    <Grid item xs={8} style={{ color: '#888' }} >{description}</Grid>
    <OverlayButtons remove={
        () => {
          const { [value]: _, ...other_values } = token.values;
          dispatch({
            type: 'ADD_TOKEN',
            token: {
              ...token,
              values: other_values
            }
          });
        }
      }
      modify={ () => setOpen(true) }
    />
    <AddDialog
      open={open}
      setOpen={setOpen}
      title='Update Value'
      buttonText='Update'
      content={ <></> }
      update={ (newValue, description) => dispatch({ type: 'UPDATE_TOKEN_VALUE', name: token.name, newValue, value, description }) }
      initialValues={[value,description]}
      mask={ v => v }
      placeholders={[ 'Value', 'Description' ]}
    />
  </Grid>;
};

const tokenStyles = {
  rule_item: {
    padding: '2px',
    marginRight: '4px',
    borderRadius: '4px',
  },
  token: {
    background: '#ffe3ad',
    border: '2px solid gold',
    '&:hover': {
      background: '#ffdda0'
    },
    '&.Mui-disabled': {
      border: '2px solid #ccc'
    }
  },
  counter: {
    background: '#85ff85',
    border: '2px solid #00d900',
    '&:hover': {
      background: '#63e963'
    },
    '&.Mui-disabled': {
      border: '2px solid #ccc'
    }
  },
  rule: {
    background: '#fcc',
    border: '2px solid #c88',
    '&:hover': {
      background: '#fbb'
    },
    '&.Mui-disabled': {
      border: '2px solid #ccc'
    }
  },
  sep: {
    background: '#ccc',
    border: '2px solid #888',
    '&:hover': {
      background: '#bbb'
    }
  }
};

const useTokenStyles = makeStyles((theme) => tokenStyles);

export const RuleItem = ({name, onClick, className=''}) => {
  const classes = useTokenStyles();

  let tokenClass = classes.token;
  if (isCounterToken(name)) {
    tokenClass = classes.counter;
  } else if (isRuleToken(name)) {
    tokenClass = classes.rule;
  } else if (isSepToken(name)) {
    tokenClass = classes.sep;
  }
  return <span onClick={onClick} className={ `${ classes.rule_item } ${ tokenClass } ${ className }` } >{name}</span>
}

const Token = ({token, dispatch}) => {
  const classes = useStyles();

  const [ open, setOpen ] = React.useState(false);

  return <Grid container className={classes.token}>
    <Grid item container direction='column' xs={3}>
      <Grid className={classes.overlay} item>
        <RuleItem name={token.name} type='token'/>
        <OverlayButtons remove={ () => dispatch({type: 'REMOVE_TOKEN', name: token.name }) }
          modify={ () => setOpen(true) }
        />
        <AddDialog
          open={open}
          setOpen={setOpen}
          title='Update Token'
          content={ <></> }
          update={ (newName, label) => dispatch({ type: 'UPDATE_TOKEN', token: { ...token, newName, label } }) }
          mask={ upcase }
          buttonText='Update'
          initialValues={[ token.name, token.label ]}
          placeholders={[ 'TOKEN_NAME', 'Token label' ]}
        />
      </Grid>
      <Grid item><Typography color='secondary'>{token.label}</Typography></Grid>
    </Grid>
    <Grid item xs={9}>
      {
        Object.keys(token.values).map(
          value => <TokenValue key={value} value={value} description={token.values[value]} dispatch={dispatch} token={token}/>
        )
      }
      <AddDialogButton
        buttonClass={classes.noprint}
        buttonText='ADD VALUE'>
        <AddDialog
          title='Add a Value'
          content={ <></> }
          update={ (value, description) => dispatch({ type: 'ADD_TOKEN_VALUE', name: token.name, value, description }) }
          mask={ v => v }
          placeholders={[ 'Value', 'Description' ]}
        />
      </AddDialogButton>
    </Grid>
  </Grid>;
};

const generate = (rule, state, prev=[]) => {
  const tokens = rule.split(/\s/);

  const results = tokens.map( token => {
    if (isCounterToken(token)) {
      const num = [1,2,3][Math.floor(Math.random() * 3)];
      if (token == '.n') return num;
      const pads = parseInt(token.slice(1,token.length - 1));
      return String(num).padStart(pads, "0");
    }
    if (isRuleToken(token)) {
      const parentRule = token.slice(1);
      if (!(parentRule in state.rules)) {
        throw new Error(`Bad parent rule ${parentRule}!`);
      }
      if (prev.includes(parentRule)) {
        throw new Error(`Circular rules detected!`);
      }
      return generate(state.rules[parentRule], state, [ ...prev, parentRule]);
    }
    if (!(token in state.tokens)) {
      throw new Error(`No such token ${token}${ prev.length > 0 ? ` in rule ${prev[prev.length-1]}` : ''}`);
    }
    const values = Object.keys(state.tokens[token].values)
    return values[Math.floor(Math.random() * values.length)];
  });

  const result = results.join('')

  return result;
}

const AddTokenButton = ({type,desc,title,items,disabled,update}) => {
  const classes = useTokenStyles();
  const [anchorEl, setAnchorEl] = React.useState(null);

  const handleClick = (event) => {
    setAnchorEl(event.currentTarget);
  };

  const handleClose = () => {
    setAnchorEl(null);
  };

  return (
    <div>
      <Tooltip title={desc}>
        <Button
          disableRipple
          className={ classes[type] }
          disabled={disabled}
          onClick={ items ? handleClick : update}>
          {title}
        </Button>
      </Tooltip>
      {
        items && <Menu
          anchorEl={anchorEl}
          keepMounted
          open={Boolean(anchorEl)}
          onClose={handleClose}>
          {
            items.map(
              (item,i) => <MenuItem key={i} value={item} onClick={ () => { handleClose(); update(item) } }>{item}</MenuItem>
            )
          }
        </Menu>
      }
    </div>
  );
}


const RuleBuilder = ({state, update, open, setOpen, initialValues=['','']}) => {
  const filteredRule = rule => rule.filter(_ => _);
  const [ ruleName, setRuleName ] = useState(initialValues[0]);
  const [ rule, setRule ] = useState(filteredRule(initialValues[1].split(/\s/)));
  const [ testResults, setTestResults ] = useState('');

  const classes = useStyles();

  const updateRule = (ruleFunc) => setRule(rule => filteredRule(ruleFunc(rule)));

  const handleCancel = () => {
    setOpen(false);
    setRuleName(initialValues[0]);
    setRule(filteredRule(initialValues[1].split(/\s/)));
    setTestResults('');
  }

  const handleAdd = () => {
    update(ruleName, filteredRule(rule).join(' '));
    handleCancel();
  }

  const testRule = () => {
    try {
      let message = 'E.g.'
      for (let count = 0; count < 3; count++) {
        message += ', ' + generate(rule.join(' '), state);
      }
      setTestResults(message);
    } catch (e) {
      setTestResults(e.message);
    }
  }

  return <Dialog open={open} onClose={() => setOpen(false)} aria-labelledby='form-dialog-title'>
    <DialogTitle>{initialValues[0] ? 'Update' : 'Add' } a Rule</DialogTitle>
    <DialogContent>
      <DialogContentText>
        A <b>rule</b> is a sequence of space-separated token or rule names.
        <br/>
        Enter a name and a new rule.
      </DialogContentText>
      <TextField
        autoFocus
        margin='dense'
       placeholder='rule_name'
        fullWidth
        value={ ruleName }
        onChange={ e => setRuleName(e.target.value.replace(/[^A-Za-z0-9_]/g, '').toLowerCase()) }
      />
    </DialogContent>
    <DialogContent>
      <Typography variant="subtitle1">Rule Builder</Typography>
      <Grid container>
        <AddTokenButton
          disabled={filteredRule(rule).length > 0}
          type='rule'
          title="Add Parent Rule"
          desc="A rule may begin with (extend) a parent rule"
          items={ Object.keys(state.rules) }
          update={ (v) => updateRule( rule => [ ...rule, '.' + v ] ) }/>
        <AddTokenButton type='token' title="Add Token" items={ Object.keys(state.tokens) }
          disabled={ isCounterToken(rule[rule.length - 1]) }
          desc="A rule may contain any number of tokens, including SEP separator tokens"
          update={ (v) => updateRule( rule => [ ...rule, v ] ) }/>
        <AddTokenButton disabled={ filteredRule(rule).length == 0 || isCounterToken(rule[rule.length - 1]) } type='counter' title="Add Counter"
          desc="A rule may end with a single counter token"
	  items={['counter', 'zero-padded counter']}
	  update={ (v) => updateRule( rule => [ ...rule, v == 'counter' ? '.n' : '.3n' ] ) }/>
      </Grid>
      <Grid container alignItems='center' style={{ height: '50px' }}>
        { filteredRule(rule).length == 0 ? <Typography style={{color:'gray'}}>No rule</Typography> : filteredRule(rule).map(
          (rule_item,i) => <RuleItem
            key={i} name={rule_item}
            className={ i == rule.length - 1 ? classes.strikeout : '' }
            onClick={ i == rule.length - 1 ? () => updateRule( rule => rule.slice(0,-1) ) : undefined }
          />
        ) }
      </Grid>
      <Grid container alignItems='center' style={{ height: '50px' }}>
        <TextField
          size='small'
          style={{width: 300}}
          value={rule.join(' ')}
          onChange={(e) => setRule( e.target.value.split(/\s/) )}
          placeholder='Raw rule string'
        />
      </Grid>
      <Grid container alignItems='center'>
        <Button disabled={ filteredRule(rule).length == 0 } onClick={ testRule }>Test Rule</Button>
      </Grid>
      <Grid container alignItems='center' style={{ width: '460px' }}>
        <Typography style={{padding: '5px' }}>{ testResults }</Typography>
      </Grid>
    </DialogContent>
    <DialogActions>
      <Button onClick={handleCancel} color='primary'>
        Cancel
      </Button>
      <Button disabled={ !ruleName || !rule.length } onClick={handleAdd} color='primary'>
        {initialValues[0] ? 'Update' : 'Add' }
      </Button>
    </DialogActions>
  </Dialog>
};



const Rule = ({name, rule, dispatch, state}) => {
  const classes = useStyles();

  const [ open, setOpen ] = React.useState(false);

  return <Grid container className={`${classes.rule} ${classes.overlay}`}>
    <Grid item xs={3}>{ name }</Grid>
    <Grid item>{ rule.split(/\s/).map( (rule_item,i) => <RuleItem key={i} name={rule_item}/>)}</Grid>
    <OverlayButtons remove={ () => dispatch({ type: 'REMOVE_RULE', name }) }
      modify={ () => setOpen(true) }
    />
    <RuleBuilder
      open={open}
      setOpen={setOpen}
      initialValues={[ name, rule ]}
      update={ (name, rule) => dispatch({ type: 'ADD_RULE', name, rule }) }
      state={state}/>
  </Grid>;
};

const RuleEditorPane = ({type, update, mask, mask2, desc, size='auto', placeholders, header, children, dialog}) => {
  const classes = useStyles();

  return <Grid className={ classes.rule_editor } style={{ flex: `1 1 ${size}`}} >
    <Card elevation={0} style={{ display: 'flex', height: '100%', flexDirection: 'column' }}>
      <CardHeader title={capitalize(type)+'s'}/>
      <CardContent style={{ padding: '0px 16px', overflow: 'hidden', flex: '1 1 auto', display: 'flex', flexDirection: 'column' }}>
        { header && <Grid container className={classes.header}>
            {
              header.map(
                (heading,i) => <Grid key={heading} xs={ i == header.length-1 ? undefined: 3 } item>{heading}</Grid>
              )
            }
          </Grid>
        }
        <Grid style={{ overflow: 'auto' }}>
        { children }
        </Grid>
      </CardContent>
      <CardActions style={{ borderTop: '1px solid #eee' }}>
        { dialog || <AddDialogButton
            buttonClass={classes.noprint}
            buttonText={ `ADD ${type.toUpperCase()}` }>
            <AddDialog
              title={`Add a ${capitalize(type)}`}
              content={desc}
              update={ update }
              mask={ mask }
              mask2={ mask2 }
              placeholders={ placeholders }
            />
          </AddDialogButton>
        }
      </CardActions>
    </Card>
  </Grid>;
};

const RuleEditor = ({project_name}) => {
  const classes = useStyles();

  const [ editedState, dispatch ] = useReducer(reducer, DEFAULT_STATE);
  const [ savedState, setSavedState ] = useState(DEFAULT_STATE);
  const [ editedScript, setEditedScript ] = useState(jsonFormat(DEFAULT_STATE));
  const [ savedScript, setSavedScript ] = useState(jsonFormat(DEFAULT_STATE));
  const [ showRevisions, setShowRevisions ] = useState(null);
  const [ comment, setComment ] = useState('');
  const [ error, setError ] = useState('');
  const [ showJson, setShowJson ] = useState(false);

  const [loading, setLoading] = useState(true)

  const changed = showJson ? editedScript != savedScript : editedState != savedState;

  const setEditedState = state => dispatch({ type: 'SET', state });

  const unifyState = config => {
    const script = jsonFormat(config);
    setEditedState(config);
    setEditedScript(script);
    setSavedState(config);
    setSavedScript(script);
    setLoading(false);
  };

  useEffect( () => {
    json_get(magmaPath(`gnomon/${project_name}/`)).then(
      ({config}) => unifyState(config)
    ).catch(
      () => setLoading(false)
    );
  }, [] );

  const saveRules = useCallback(
    () => {
      const newState = showJson ? JSON.parse(editedScript) : editedState;
      json_post(magmaPath(`gnomon/${project_name}`), { config: newState, comment }).then(
        () => {
          unifyState(newState);
          setError('');
        }
      ).catch(
        e => e.then( ({errors}) =>  setError( errors.join('; ')))
      );
    }, [ editedState, editedScript, savedState, showJson, comment ]
  );

  const revertRules = useCallback(
    () => {
      setEditedState(savedState);
      setEditedScript(savedScript);
      setError('');
      setComment('');

    }, [ editedState, savedState ]
  );

  return <Grid style={{ height: 'calc(100% - 61px)', overflow: 'hidden' }}>
    <ProjectHeader project_name={project_name} className={classes.header}>
      <Grid item className={classes.buttons} container alignContent='flex-start' justifyContent='flex-start'>
      {
        changed && <>
            <Grid item>
              <TextField
                size='small'
                style={{width: 300}}
                value={comment}
                onChange={(e) => setComment(e.target.value)}
                placeholder='Revision comment'
              />
            </Grid>
            <Grid item>
              <Button
                disabled={comment == ''}
                onClick={ saveRules }>Save</Button>
            </Grid>
            <Grid item>
              <Button color='secondary' onClick={ revertRules }>Revert</Button>
            </Grid>
        </>
      }
      <Tooltip title={showJson ? 'show form' : 'show json'}>
        <IconButton
          disabled={changed}
          onClick={() => {
            setShowJson(!showJson);
            setError('');
          }}
          size='small'
          aria-label='revision history'
          color={showJson ? 'primary' : 'default'}
        >
          <CodeIcon />
        </IconButton>
      </Tooltip>
      <Tooltip title='revision history'>
        <IconButton
          className={classes.noprint}
          onClick={() => setShowRevisions(true)}
          size='small'
          aria-label='revision history'
        >
          <HistoryIcon />
        </IconButton>
      </Tooltip>
      {showRevisions != null && (
        <RevisionHistory
          getRevisions={() =>
            json_get(magmaPath(`gnomon/${project_name}/revisions`))
          }
          dateField='created_at'
          open={showRevisions}
          revisionDoc={(revision) =>
            JSON.stringify(revision.config, null, 2)
          }
          update={({config}) => {
            dispatch({ type: 'SET', state: config});
            setShowRevisions(false);
          }}
          onClose={() => setShowRevisions(false)}
        />
      )}
      <Grid item style={{ flex: '1 1 auto'}}>
      {
        error && <Typography color='error'>{error}</Typography>
      }
      </Grid>
      <GnomonToolbar project_name={project_name}/>
      </Grid>
    </ProjectHeader>

    {
      loading ? <>
        <AutorenewIcon className={classes.loadingIcon}/>
        Loading
      </> : 
      showJson ? (<RuleScript script={editedScript} update={setEditedScript}/>) :
      <Grid container direction='row' style={{ overflow: 'hidden', height: 'calc(100% - 49px)' }}>
        <Grid item container direction='column' style={{ flex: '1 1 50%', width: 'auto', height: '100%'}}>
          <RuleEditorPane
            type='rule'
            header={[ 'Label', 'Rule' ]}
            desc={
              <>
                A <b>rule</b> is a sequence of space-separated token or rule names.
                <br/>
                Enter a name and a new rule.
              </>
            }
            mask={ v => v.replace(/[^A-Za-z0-9_]/g, '').toLowerCase() }
            dialog={
              <AddDialogButton
                buttonClass={classes.noprint}
                buttonText='ADD RULE'>
                <RuleBuilder
                  update={ (name, rule) => dispatch({ type: 'ADD_RULE', name, rule }) }
                  state={editedState}/>
              </AddDialogButton>
            }
            placeholders={['rule_name', 'Rule']}>
              {
                Object.keys(editedState.rules).map(
                  name => <Rule key={name} state={editedState} name={name} rule={editedState.rules[name]} dispatch={dispatch}/>
                )
              }
          </RuleEditorPane>
        </Grid>
        <Grid item container direction='column' style={{ width: 'auto', height: '100%', flex: '1 1 50%', flexWrap: 'nowrap' }}>
          <RuleEditorPane type='token'
            desc='Enter a token name and a label.'
            update={ (name, label) => dispatch({ type: 'ADD_TOKEN', token: { name, label, values: {} } }) }
            mask={ upcase }
            header={[ 'Name', 'Value', 'Description' ]}
            size='66%'
            placeholders={['TOKEN_NAME', 'Token label']}>
            {
              Object.keys(editedState.tokens).map(
                name => <Token key={name} token={editedState.tokens[name]} dispatch={dispatch}/>
              )
            }
          </RuleEditorPane>
          <RuleEditorPane type='synonym'
            desc='Add a pair of synonyms.'
            update={ (name1,name2) => dispatch({ type: 'ADD_SYNONYM_SET', set: [ name1, name2 ]}) }
            mask={ upcase }
            mask2={ upcase }
            size='33%'
            placeholders={['TOKEN_NAME1', 'TOKEN_NAME2']}>
            {
              editedState.synonyms?.map(
                (synonym_set,i) => <Synonym key={i} pos={i} set={synonym_set} dispatch={dispatch}/>
              )
            }
          </RuleEditorPane>
        </Grid>
      </Grid>
    }
  </Grid>;
};

export default RuleEditor;
